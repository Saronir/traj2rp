# Reproducible Python environments

The wheel is pure Python and includes the coordinate profile. It runs outside a checkout, with no `PYTHONPATH` setting or dependency on the dosimetry toolkit, EGSnrc, a viewer, a GPU, an Eclipse installation or an external DICOM executable. Runtime data stay in local files.

## Upgrade an existing 0.1.0 or 0.2.0 logs environment

The dependency pins are unchanged. If you have the release wheel, activate the existing environment and run

```bash
python -m pip install --no-deps --upgrade ~/Downloads/traj2rp-0.3.0-py3-none-any.whl
python -m traj2rp doctor --logs
```

To keep developing from an editable checkout, install the updated source with `python -m pip install --no-deps -e .` instead. Previous output folders stay intact. Use the current version for a fresh review if you need the single-channel export route.

## Dependency boundaries

| Path | Pinned CPython 3.12 environment | Purpose |
|---|---|---|
| Core | NumPy 2.3.5 and pydicom 3.0.2 | Parser arrays, existing proxy match, numerical checks and RP writing |
| Logs | NumPy 2.6.0, pydicom 2.4.5, pylinac 3.51.0 and the pinned dependencies in `requirements/logs-py312.txt` | All core paths and binary VOSTL ingestion |
| Development | Above plus a build frontend if rebuilding | Unit tests use Python's standard library |

The package metadata permits Python 3.11 and newer. The supplied environment pins and release tests target CPython 3.12. Use the same interpreter and pins for preview and export. The logs extra constrains pydicom to 2.4.5 because this pylinac release requires pydicom below 3. A single forced installation of both requirements files will fail resolution. In the connected install, allow pip to build the pure Python `future==0.18.3` wheel required by `py-linq`. A wheels-only download from an empty cache can fail on that dependency.

## Editable install from the source tree

For raw trajectory logs follow the Linux source install in the [README](../README.md). If Python 3.12 is missing, an existing Conda installation can create the interpreter and environment. You can also use `uv venv --python 3.12 --seed .venv` in place of the Python venv command when uv is installed.

For array-only work use these commands from the checkout.

```bash
python3.12 -m venv .core
source .core/bin/activate
python -m pip install -r requirements/core-py312.txt -e .
python -m pip check
python -m traj2rp doctor
```

For a Windows source installation with binary logs use PowerShell from the checkout.

```powershell
py -3.12 -m venv .venv
$py = ".\.venv\Scripts\python.exe"
& $py -m pip install -r requirements/logs-py312.txt -e ".[logs]"
& $py -m pip check
& $py -m traj2rp doctor --logs
```

## Build the release separately

The checkout includes source and manifests. To prepare an offline application and dependency set, use a connected machine with the same OS, architecture and Python minor version as the target. Start in the checkout and run

```bash
python3.12 -m venv .build
.build/bin/python -m pip wheel --wheel-dir wheelhouse -r requirements/logs-py312.txt '.[logs]'
```

Copy the wheelhouse and requirements directory to the target through an approved transfer process. At the target run

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install --no-index --find-links wheelhouse -r requirements/logs-py312.txt traj2rp==0.3.0
.venv/bin/python -m pip check
.venv/bin/python -m traj2rp doctor --logs
```

## Check the environment

From the source root run `python -m unittest discover -s tests -v` using the interpreter that has the package installed. The core suite skips binary conversion and binary replay while testing the missing-reader message. The logs suite exercises the binary reader. The first pylinac import may initialize a local Matplotlib font cache.

| Symptom | Check |
|---|---|
| Binary reader unavailable or error importing pylinac | Run `doctor --logs` and `python -m pip check` in the exact environment running the command |
| Incompatible pydicom constraints | Recreate the desired environment in a new directory and select only one pin file |
| No wheel for future | Use the separate offline release on Windows x64 or run `pip wheel` on a matching connected host |
| File not found | Resolve paths relative to the manifest and check the per-beam NPZ sidecar |
| Review or artifact changed | Re-run preview in a fresh folder after reviewing the differences |
| Existing output | Select a new path. The program preserves existing results |
