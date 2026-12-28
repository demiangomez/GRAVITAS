<img src="src/gravitas_adjust/data/logo.svg" width="96" alt="Logo of GRAVITAS">

# GRAVITAS

GRAVITAS adjusts relative gravity lines and absolute gravity stations into a gravity network. It is a program with
windows for macOS, Windows and Linux. This is the Python version (2.0), in development; it gives the same results as the
MATLAB version.

## Install

You do not need to have Python. Open the Terminal (macOS, Linux) or PowerShell (Windows) and copy these lines.

macOS and Linux:

```
curl -LsSf https://astral.sh/uv/install.sh | sh
```

Windows:

```
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
```

Close the window, open a new one and install GRAVITAS:

```
uv tool install --python 3.13 gravitas-adjust
```

If you already use Python (3.11 or later): `pip install gravitas-adjust`.

## Use

```
gravitas
```

opens the program (if the command is not found, type `uv tool update-shell` and open a new window). To try it with a small network made with known gravity values:

```
gravitas --example gravitas_example
```

makes the folder `gravitas_example` with the line files, the calibration tables, the coordinates, the absolute gravity
values and the solution that you should obtain (`expected_solution.txt`).

- Projects of the MATLAB version: open their folder. GRAVITAS imports them into a new folder and does not change them.
  This needs one more package: `uv tool install --python 3.13 "gravitas-adjust[matlab]"`. It is ready to use on Macs with
  an Apple processor and on Windows and Linux computers with an Intel or AMD processor; on others it needs a C compiler.
- The free-air and Bouguer anomalies need the EGM2008 geoid grid (1 x 1 arc-minute). GRAVITAS offers to download it
  (828 MB, only once) the first time you save a solution, or you choose the file if you have it.
- The relief of the maps is downloaded from NOAA (a few hundred kilobytes for each region) and kept on your computer. Set
  the environment variable `GRAVITAS_NO_DOWNLOAD` to 1 to avoid it.

## Update and remove

```
uv tool upgrade gravitas-adjust
uv tool uninstall gravitas-adjust
```

## Authors

Demián D. Gómez, Franco S. Sobrero, Kevin Ahlgren and Michael G. Bevis. To cite GRAVITAS, see `CITATION.cff`.

## Use of AI tools

AI tools were used to translate the code from MATLAB to Python and to systematize the tests.
