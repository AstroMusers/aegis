from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq, fsolve
import pandas as pd
from radio_module import *
from repository_paths import get_repository_path, wind_prediction_path
from tdpy.numerics import find_nearest_index
from tdpy.verbosity import print

DATA_DIR = get_repository_path()


# Read CSV using pandas
filename = str(DATA_DIR / "NASA3004.csv")
print(f"Reading from {filename}...")
data = pd.read_csv(filename, comment="#")

# Extract columns into separate arrays
names = data['pl_name'].to_numpy()
semis = data['pl_orbsmax'].to_numpy()  # [AU]
masses = data['st_mass'].to_numpy()  # [M_sun]
ages = data['st_age'].to_numpy()  # [Gyr]
spects = data["st_spectype"].fillna("NA").to_numpy()
specs = np.array([s[0] for s in spects])


spectral_color = {"M": "xkcd:dark red",
                  "K": "xkcd:tomato red",
                  "G": "xkcd:mango",
                  "F": "xkcd:sunflower yellow"
                  }


def parker_wind_residual(v, T, M, r, *, temperature_fit=False):
    """Evaluate the Parker-wind residual for the temperature or speed fit."""
    gravity = m_p * G * M if temperature_fit else 4 * (m_p * G * M)
    return (v**2 * m_p / (k_b * T)) - np.log((v**2 * m_p / (k_b * T))) - 4 * np.log((4 * k_b * T * r) / (m_p * G * M)) - gravity / (4 * k_b * T * r) + 3


def _solve_wind_speed(radius, temperature, mass, critical, target_name):
    if not all(np.isfinite(value) and value > 0 for value in (radius, temperature, mass, critical)):
        raise ValueError(f'Wind inputs must be finite and positive for {target_name}')
    sonic_speed = sound_speed(temperature)
    if radius < critical:
        guess = 0
    elif target_name in ('IRAS 04125+2902 b', 'CI Tau c'):
        guess = 3.5
    else:
        guess = 3

    def residual(log_speed):
        return parker_wind_residual(10**log_speed, temperature, mass, radius)

    solution, info, status, _ = fsolve(residual, np.array([guess]), full_output=True)
    speed = 10**solution[0]
    correct_branch = speed < sonic_speed if radius < critical else speed >= sonic_speed
    if status == 1 and np.isfinite(speed) and correct_branch and abs(info['fvec'][0]) < 1e-6:
        return speed

    constant = 4 * (np.log(radius / critical) + critical / radius) - 3

    def scaled_residual(log_ratio):
        return np.exp(2 * log_ratio) - 2 * log_ratio - constant

    boundary = -1. if radius < critical else 1.
    while scaled_residual(boundary) < 0 and abs(boundary) < 256:
        boundary *= 2
    left, right = sorted((0., boundary))
    log_ratio = brentq(scaled_residual, left, right)
    speed = sonic_speed * np.exp(log_ratio)
    final_residual = parker_wind_residual(speed, temperature, mass, radius)
    if not np.isfinite(speed) or speed <= 0 or not np.isfinite(final_residual) or abs(final_residual) >= 1e-6:
        raise RuntimeError(f'Could not solve wind speed for {target_name} at {radius} AU')
    return speed


def profile_plot(dfs, save=False, show=False):

    fig, axs = plt.subplots(2, 2, figsize=(6, 6), sharex=True, sharey=True)

    plotted_spectral_types = set()

    for k, (type, df) in enumerate(dfs.items()):
        ax = axs[k // 2, k % 2]
        for i in range(len(df.rs)):
            crit_index = find_nearest_index(df.rs[i], df.rs[i][0]*10)
            ax.plot(df.rs[i][crit_index], df.ws[i][crit_index], "k*", markersize=3, alpha=0.5)
            if i == 0 and k == 0:
                ax.plot([], [], "k*", label="$r_c$", markersize=10)
            color = spectral_color.get(type, "black")
            ax.plot(df.rs[i], df.ws[i], color=color, alpha=0.1)
            if type not in plotted_spectral_types:
                plt.plot([], [], label=type, color=color)
                plotted_spectral_types.add(type)
        ax.set(yscale="log", xscale="log")
        ax.grid(False)
        ax.set_ylim(10, 5000)
        ax.set_xlim(3e-5, 50)
        retro_noir(ax)

    fig.supylabel(r"Parker Wind Speed [km s$^{-1}$]")
    fig.supxlabel("Distance From Host Star [AU]")
    fig.suptitle("\n")
    lines_labels = [ax.get_legend_handles_labels() for ax in fig.axes]
    lines, labels = [sum(lol, []) for lol in zip(*lines_labels)]
    fig.legend(lines, labels, loc="upper center", bbox_to_anchor=(0.5, 1), ncol=5, frameon=True, shadow=True)
    plt.subplots_adjust(top=0.85)  # Increase top margin to make space for the legend
    plt.tight_layout()  # Adjust rect parameter to leave space for the legend

    if save:
        output_path = DATA_DIR / "winds.pdf"
        print(f"Writing to {output_path}...")
        plt.savefig(output_path)

    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


def run_wind_simulation(save=True, show=False):
    targets = np.vectorize(v_at_1_au)(ages)  # [km / s]

    temperatures = []  # [K]

    for i in range(len(ages)):
        v = targets[i]  # [km / s]
        M = masses[i]  # [M_sun]
        t = ages[i]  # [Gyr]

        def func(T):
            T = 10**T
            return parker_wind_residual(v, T, M, 1, temperature_fit=True)

        guess = np.array([6.74])
        soln = fsolve(func, guess)
        actual = 10**soln[0]  # [K]
        temperatures.append(actual)

    radial_ranges = []
    wind_speeds = []
    speed_functions = []

    for j in range(len(ages)):
        M = masses[j]
        t = ages[j]
        T = temperatures[j]  # [K]
        a = semis[j]  # [AU]

        r_c = critical_radius(M, T)  # [AU]

        def v_for_r(r, T=T, M=M, target_critical_radius=r_c, target_name=names[j]):
            return _solve_wind_speed(r, T, M, target_critical_radius, target_name)

        speed_functions.append(v_for_r)

        r_values = np.logspace(np.log10(0.1*r_c), np.log10(200*r_c), 100)  # [AU]
        v_values = [v_for_r(r) for r in r_values]  # [km / s]

        radial_ranges.append(r_values)
        wind_speeds.append(v_values)

    data1 = {"names": names,
             "rs": radial_ranges,
             "ws": wind_speeds,
             "specs": specs}
    df = pd.DataFrame(data1)
    df["star_names"] = df["names"].str[:-1]
    df = df.drop_duplicates(subset=["star_names"])
    df = df[df["specs"] != "N"]
    df = df[df["specs"] != "A"]

    grouped = df.groupby("specs")
    dfs = {category: group.reset_index(drop=True) for category, group in grouped}

    figure = profile_plot(dfs, save=save, show=show)

    problem = False
    for i in range(len(wind_speeds)):
        profile = wind_speeds[i]
        if not non_decreasing(profile[5:]):
            problem = True
            print(f"Problem with Profile {i}!")

    if not problem:
        print("All good, fantastic work!")
        speeds_at_distance = []
        for i in range(len(wind_speeds)):
            a = semis[i]  # [AU]
            speed_function = speed_functions[i]
            v = speed_function(a)  # [km / s]
            speeds_at_distance.append(v)

    temperatures = np.round(np.array(temperatures))  # [K]
    speeds_at_distance = np.round(np.array(speeds_at_distance))  # [km / s]
    results = np.vstack((names, temperatures, speeds_at_distance))
    results = results.T

    column_headers = ["Name", "Corona Temp. (K)", "Wind Speed (km/s)"]
    windfile = str(wind_prediction_path(filename, directory=DATA_DIR))
    wind_output_path = Path(windfile)
    print(f"Writing to {wind_output_path}...")
    with wind_output_path.open(mode="w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file, delimiter="\t")
        writer.writerow(column_headers)
        writer.writerows(results)

    index = np.flatnonzero(names == "tau Boo b").item()
    wind_npz_path = DATA_DIR / "taub_wind.npz"
    print(f"Writing to {wind_npz_path}...")
    np.savez(wind_npz_path, ranges=radial_ranges[index], speeds=wind_speeds[index])
    return figure


if __name__ == "__main__":
    run_wind_simulation(show=True)
