from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
try:
    from adjustText import adjust_text
except ImportError:
    adjust_text = None
from radio_module import *
import matplotlib.colors as mcolors
import matplotlib.patheffects as path_effects

from coordinate_formatting import one_format, three_format, two_format, zero_format
from repository_paths import get_repository_path
from tdpy.verbosity import print

DATA_DIR = get_repository_path()
plt.rcParams['figure.figsize'] = [7, 4]

print(f"Reading from {DATA_DIR / 'obs_table.csv'}...")
df = pd.read_csv(DATA_DIR / "obs_table.csv")

norm = mcolors.PowerNorm(gamma=0.3)  # Adjust gamma to control brightness

cmap = plt.cm.jet
cmap1 = plt.cm.turbo

print(f"Reading from {DATA_DIR / 'observables.npz'}...")
which_data = np.load(DATA_DIR / "observables.npz")
lofar = which_data["lofar"]
nenufar = which_data["nenufar"]
mwa = which_data["mwa"]
ugmrt = which_data["ugmrt"]

which = [lofar, nenufar, ugmrt, mwa]
tel_names = np.array(["LOFAR", "NenuFAR", "uGMRT", "MWA"])

LOFAR_lat = 54.9
NenuFAR_lat = 47.38
MWA_lat = -26.7
uGMRT_lat = 19.1

lats = np.array([LOFAR_lat, NenuFAR_lat, uGMRT_lat, MWA_lat])


def formatter(s):
    main, m, sec = s.split(":")
    val = abs(float(main)) + float(m)/60 + float(sec)/3600
    sign = s[0]
    if sign.isdigit() or sign == "+":
        return val
    elif sign == "-":
        return -val


all_df = df[["Name", "RA (J2000)", "DEC (J2000)"]].copy()

all_df["ra"] = all_df["RA (J2000)"].apply(formatter)
all_df["dec"] = all_df["DEC (J2000)"].apply(formatter)


def max_elev(ra, dec, obs_lat):
    return max(0, 90 - abs(dec - obs_lat))


def time_above_elevation(ra, dec, lat, min):
    dec, lat = dec/180*np.pi, lat/180*np.pi
    LST = np.linspace(0, 24, 1000)
    LHA = LST - ra
    LHA = LHA * 15 / 180 * np.pi
    h = np.arcsin(np.sin(lat) * np.sin(dec) + np.cos(lat) * np.cos(dec) * np.cos(LHA))
    cond = np.where(h > min/180 * np.pi)
    frac = len(h[cond]) / len(h)
    return frac*24


def possible_time_for_target(name, min=20, default=True, obs="LOFAR"):
    if default:
        tel = []
        latits = []
        times = []
        for ind, obs in enumerate(which):
            if name in obs:
                lat = lats[ind]
                latits.append(lat)
                tel.append(ind+1)
                ra, dec = all_df["ra"][df["Name"] == name], all_df["dec"][df["Name"] == name]
                t = time_above_elevation(ra, dec, lat, min)[0]
                times.append(t)
    else:
        indxobs = np.flatnonzero(tel_names == obs)
        if indxobs.size == 0:
            raise ValueError("Unknown observatory: %s" % obs)
        tel = [obs]
        latits = [lats[indxobs[0]]]
        ra, dec = all_df["ra"][df["Name"] == name], all_df["dec"][df["Name"] == name]
        times = [time_above_elevation(ra, dec, latits[0], min)[0]]
    df_times = pd.DataFrame({"tel": tel,
                             "times": times})
    df_times = df_times.sort_values(by="times", ascending=False)
    tel_list = [x for x in df_times["tel"]]
    tel_list_str = ""
    for tel in tel_list:
        if tel_list_str != "" and tel_list.index(tel) != len(tel_list):
            tel_list_str += ", " + str(tel)
        else:
            tel_list_str += str(tel)

    latits = np.array(latits)
    lat = latits[np.where(np.array(times) == np.max(times))]
    ra, dec = all_df["ra"][df["Name"] == name], all_df["dec"][df["Name"] == name]
    h = time_above_elevation(ra, dec, lat, min)[0] // 1
    minutes = (time_above_elevation(ra, dec, lat, min)[0] - time_above_elevation(ra, dec, lat, min)[0] // 1)*60
    return tel_list_str, f"{h:.0f}h {minutes:.0f}m"


max_elev = np.vectorize(max_elev)
time_above_elevation = np.vectorize(time_above_elevation)
possible_time_for_target = np.vectorize(possible_time_for_target)


def generate_final_table(input_path=None, output_path=None):
    if input_path is None:
        input_path = DATA_DIR / "obs_table.csv"
    if output_path is None:
        output_path = DATA_DIR / "final-table.csv"

    print(f"Reading from {input_path}...")
    final = pd.read_csv(input_path)
    final[["Telescope", "t20"]] = final["Name"].apply(lambda x: pd.Series(possible_time_for_target(x)))
    final["a (AU)"] *= 1e2
    final.rename(columns={"a (AU)": "a (10^-2 AU)"}, inplace=True)

    final["Mass (MJ)"] = final["Mass (MJ)"].apply(three_format)
    final["a (10^-2 AU)"] = final["a (10^-2 AU)"].apply(one_format)
    final["Radius (RJ)"] = final["Radius (RJ)"].apply(two_format)
    final["d (pc)"] = final["d (pc)"].apply(zero_format)
    final["t (Gyr)"] = final["t (Gyr)"].apply(two_format)
    final["vmax"] = final["vmax"].apply(zero_format)
    final["Phi (mJy)"] = final["Phi (mJy)"].apply(two_format)

    print(f"Writing to {output_path}...")
    final.to_csv(output_path, index=False)
    return final


obs = [LOFAR_lat, NenuFAR_lat, uGMRT_lat, MWA_lat]
obs_names = ["LOFAR", "NenuFAR", "uGMRT", "MWA"]

ras = np.linspace(0, 24, 200)
decs = np.linspace(-90, 90, 200)

ras, decs = np.meshgrid(ras, decs)


def compute_elevation_maps():
    results = []
    for i in range(len(obs)):
        result = max_elev(ras, decs, obs[i])
        results.append(result)
    return results


def visibility_plot(results=None, save=False, show=False):
    if results is None:
        results = compute_elevation_maps()

    plt.rcParams['font.size'] = 7
    fig, axs = plt.subplots(len(obs), 2, figsize=(7, 9))

    for i in range(len(results)):
        result = results[i]
        ax_0, ax_1 = axs[:, 0], axs[:, 1]
        ax = ax_0[i]
        ax1 = ax_1[i]

        cp = ax.imshow(result, cmap=cmap, origin="lower",
                       extent=[ras.min(), ras.max(), decs.min(), decs.max()], aspect="auto")
        fig.colorbar(cp, label=r"Max. Elevation Angle ($\degree$)", ax=ax, extend="both")
        ax.set_title(obs_names[i])
        ax.set_xlabel(r'R.A. (h)')
        ax.set_ylabel(r'DEC ($\degree$)')

        df1 = all_df[all_df["Name"].isin(which[i])].reset_index(drop=True)
        for index, row in df1.iterrows():
            name = row['Name']
            ra = row['ra']
            dec = row['dec']
            ax.plot(ra, dec, 'o', color='white', markersize=7, markeredgewidth=1, markeredgecolor='black')
            ax1.plot(ra, dec, 'o', color='white', markersize=7, markeredgewidth=1, markeredgecolor='black')

        texts = [
            ax.text(
                df1.ra[k], df1.dec[k], df1.Name[k],
                ha='center', va='center',
                color='white',
                path_effects=[
                    path_effects.Stroke(linewidth=0.5, foreground='black'),
                    path_effects.Normal()
                ]
            )
            for k in range(len(df1["Name"]))
        ]
        texts1 = [
            ax1.text(
                df1.ra[k], df1.dec[k], df1.Name[k],
                ha='center', va='center',
                color="white",
                path_effects=[
                    path_effects.Stroke(linewidth=0.5, foreground='black'),
                    path_effects.Normal()
                ]
            ) for k in range(len(df1["Name"]))]

        res1 = time_above_elevation(ras, decs, obs[i], 20)
        cp = ax1.imshow(res1, cmap=cmap1, origin="lower",
                        extent=[ras.min(), ras.max(), decs.min(), decs.max()], aspect="auto")
        fig.colorbar(cp, label=r"Time above $20\degree$ (Hours/day)", ax=ax1, extend="both")
        ax1.set_title(obs_names[i])
        ax1.set_xlabel(r'R.A. (h)')
        ax1.set_ylabel(r'DEC ($\degree$)')

        retro_noir(ax)
        retro_noir(ax1)

        if adjust_text is not None:
            adjust_text(texts, ax=ax)
            adjust_text(texts1, ax=ax1)

    plt.subplots_adjust(hspace=0.6)

    if save:
        output_path = DATA_DIR / "visibility.pdf"
        print(f"Writing to {output_path}...")
        fig.savefig(output_path)

    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


if __name__ == "__main__":
    generate_final_table()
    results = compute_elevation_maps()
    visibility_plot(results, save=True, show=True)
