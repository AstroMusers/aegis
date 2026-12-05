import os
from pathlib import Path

from tdpy.paths import RepositoryPaths


PATH_ENV_VAR = "AEGIS_PATH"
os.environ.setdefault(PATH_ENV_VAR, str(Path(__file__).resolve().parent))
_REPOSITORY_PATHS = RepositoryPaths(PATH_ENV_VAR)

get_repository_path = _REPOSITORY_PATHS.get_repository_path
get_data_path = _REPOSITORY_PATHS.get_data_path
get_visuals_path = _REPOSITORY_PATHS.get_visuals_path


def wind_prediction_path(catalog_path, *, directory=None):
	catalog_path = Path(catalog_path)
	output_directory = catalog_path.parent if directory is None else Path(directory)
	return output_directory / f"stellar_wind_predictions_{catalog_path.stem[4:]}.tsv"