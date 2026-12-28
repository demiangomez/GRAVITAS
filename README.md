<img src="src/gravitas_adjust/data/logo.svg" width="96" alt="Logo of GRAVITAS">

# GRAVITAS

GRAVITAS adjusts relative gravity lines and absolute gravity stations into a gravity network. It is a program with
windows for macOS, Windows and Linux.

This is the current version of GRAVITAS, written in Python. It replaces the MATLAB version (1.1.0), which is no longer
maintained and is kept in the tag `matlab-1.1.0` of this repository. GRAVITAS imports the projects of the MATLAB version.

**[User guide](docs/USER_GUIDE.md)** ([PDF](docs/GRAVITAS_user_guide.pdf)) · [Changes](CHANGELOG.md)

## Install

You do not need Python or MATLAB. Open the Terminal (macOS, Linux) or PowerShell (Windows), copy the command for your
operating system, paste it in the window, and press Enter.

macOS and Linux:

```
curl -LsSf https://astral.sh/uv/install.sh | sh
```

Windows:

```
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
```

Close the window of Terminal or PowerShell, open a new window, and type the command that installs GRAVITAS:

```
uv tool install --python 3.13 gravitas-adjust
```

If you already use Python (3.11 or later): `pip install gravitas-adjust`.

## Use

```
gravitas
```

This command opens GRAVITAS. If the command is not found, type `uv tool update-shell` and open a new window of Terminal or
PowerShell. To try GRAVITAS with a small example network:

```
gravitas --example gravitas_example
```

This command creates the folder `gravitas_example`, with the gravity readings, the calibration tables, the station
coordinates, the absolute gravity values and the expected solution (`expected_solution.txt`).

- Projects of the MATLAB version: open their folder. GRAVITAS imports the project into a new folder and does not change
  the original project. This needs one more package: `uv tool install --python 3.13 "gravitas-adjust[matlab]"`. On Macs
  with an Apple processor, and on Windows and Linux computers with an Intel or AMD processor, no compiler is needed.
  Other computers need a C compiler.
- The free-air and Bouguer anomalies need the EGM2008 geoid grid (1 x 1 arc-minute). GRAVITAS offers to download it
  (828 MB, only once) the first time you save a solution, or you choose the file if you have it.
- The relief of the maps is downloaded from NOAA (a few hundred kilobytes for each region) and kept on your computer. Set
  the environment variable `GRAVITAS_NO_DOWNLOAD` to 1 to avoid it.

## Update and remove

```
uv tool upgrade gravitas-adjust
uv tool uninstall gravitas-adjust
```

## Report a problem

Use the [Issues page](https://github.com/demiangomez/GRAVITAS/issues): describe the problem, the steps to reproduce it, and
any error message. The Issues page is public.

## Authors

Franco S. Sobrero, Demián D. Gómez, Kevin Ahlgren and Michael G. Bevis. To cite GRAVITAS, see `CITATION.cff`.

## Use of AI tools

AI tools were used to translate the code from MATLAB to Python and to systematize the tests.
