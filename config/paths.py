"""Locations of all inputs and outputs, relative to this package.
Default layout: Research_Code/ and Research_Data/ side by side; files that cannot be redistributed go in Research_Data/external/
(see Research_Data/README.md). Override with environment variables HIP_DATA, HIP_EXTERNAL, and HIP_WORK."""
import os
from pathlib import Path
CODE = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get('HIP_DATA', CODE.parent / 'Research_Data')).resolve()
EXTERNAL = Path(os.environ.get('HIP_EXTERNAL', DATA / 'external')).resolve()
WORK = Path(os.environ.get('HIP_WORK', CODE / 'output')).resolve()
RAW = DATA / 'raw'                          # raw inputs in the separate data package
NATIONAL = RAW / 'national_sources'         # published national hospital, audit, registry, and claims data
REVIEW = DATA / 'systematic_review'         # search, screening, and extraction files of the systematic search
INTERMEDIATE = DATA / 'intermediate'        # outputs of stages 1-3 used by stage 4
# inputs obtained by the user (not redistributed)
GBD_DOWNLOADS = EXTERNAL / 'gbd_downloads'  # zip files exactly as downloaded from the GBD Results Tool
GBD_EXTRACT = EXTERNAL / 'gbd2023_hip_fracture_204_locations.csv.gz'   # built by 00_gbd_extract/build_gbd_extract.py
GBD_HIERARCHY = EXTERNAL / 'gbd_results_hierarchy.json'
GBD_METADATA = EXTERNAL / 'gbd_results_metadata_en.json'
WPP = EXTERNAL / 'WPP2024_PopulationByAge5GroupSex_Medium.csv.gz'
IHME_SOURCES = EXTERNAL / 'ihme_sources'    # GBD Sources Tool pages, saved by 01_hospital_data/fetch_sources.py
LITERATURE = EXTERNAL / 'literature'        # published supplementary files read by the code
COHORTS = {k: EXTERNAL / 'cohorts' / k for k in ('HRS', 'KLoSA', 'ELSA', 'SHARE', 'MHAS', 'CHARLS', 'LASI')}
# outputs
STAGE1, STAGE2, STAGE3, STAGE4 = (WORK / f'stage{i}' for i in (1, 2, 3, 4))
for _d in (STAGE1, STAGE2, STAGE3, STAGE4):
    for _s in ('derived', 'results', 'tables'): (_d / _s).mkdir(parents=True, exist_ok=True)
def _stage_in(i):
    """Outputs of stage i as read by later stages: the rerun outputs when stage i has been completed (marker file), else the copies
    shipped in Research_Data/intermediate (stage 4 can start from these; stages 2 and 3 need the earlier stages rerun first)."""
    w = WORK / f'stage{i}'
    return w if (w / 'COMPLETED').exists() else INTERMEDIATE / f'stage{i}'
STAGE1_IN, STAGE2_IN, STAGE3_IN = _stage_in(1), _stage_in(2), _stage_in(3)
