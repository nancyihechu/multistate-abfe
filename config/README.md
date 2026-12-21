# config/

* `states.yaml` — systems, ligands, protonation/tautomer states and assay conditions.
* `lambda_schedules.yaml` — lambda vectors (34 complex, 20 water windows) read by
  `setup/05_write_windows.py`. Loaded and checked by `analysis/config.py`
  (`tests/test_config.py`).
