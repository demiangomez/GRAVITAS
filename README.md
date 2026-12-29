<img src="src/gravitas_adjust/data/logo.svg" width="96" alt="Logo of GRAVITAS">

# GRAVITAS

GRAVITAS adjusts relative gravity lines and absolute gravity stations into a gravity network. It has a graphical
interface and runs on macOS, Windows and Linux.

This is the current version of GRAVITAS, written in Python. It replaces the MATLAB version (1.1.0), which is no longer
maintained and is kept in the tag `matlab-1.1.0` of this repository.

If you have projects made with the MATLAB version, you can open them in this version: GRAVITAS makes a converted copy and
does not change the original project.

**[User guide](docs/USER_GUIDE.md)** ([PDF](docs/GRAVITAS_user_guide.pdf)) · [Changes](CHANGELOG.md)

## Install

GRAVITAS needs Python 3.11, 3.12 or 3.13. You do not need MATLAB. The preferred method is `pip`:

```
pip install gravitas-adjust
```

If you use Anaconda, install GRAVITAS in its own environment. Activate the environment in each new terminal:

```
conda create -n gravitas python=3.13
conda activate gravitas
pip install gravitas-adjust
```

If you do not have Python, or if `pip` shows an error, see [Install GRAVITAS](docs/USER_GUIDE.md#1-install-gravitas) in the user
guide.

## Use

```
gravitas
```

This command opens GRAVITAS. To try GRAVITAS with a small example network:

```
gravitas --example gravitas_example
```

This command creates the folder `gravitas_example`, with the gravity readings, the calibration tables, the station
coordinates, the absolute gravity values and the expected solution (`expected_solution.txt`).

- Projects of the MATLAB version: open their folder. GRAVITAS imports the project into a new folder and does not change
  the original project. This needs one more package: `pip install "gravitas-adjust[matlab]"`. With Python 3.11 to 3.13, on Macs
  with an Apple processor, and on Windows and Linux computers with an Intel or AMD processor, no compiler is needed.
  Other computers need a C compiler.
- The free-air and Bouguer anomalies need the EGM2008 geoid grid (1 x 1 arc-minute). GRAVITAS offers to download it
  (828 MB, only once) the first time you save a solution, or you choose the file if you have it.
- The relief of the maps is downloaded from NOAA (a few hundred kilobytes for each region) and kept on your computer. Set
  the environment variable `GRAVITAS_NO_DOWNLOAD` to 1 to avoid it.

## Update and remove

```
pip install --upgrade gravitas-adjust
pip uninstall gravitas-adjust
```

If you installed GRAVITAS with `uv`: `uv tool upgrade gravitas-adjust` and `uv tool uninstall gravitas-adjust`.

## Report a problem

Use the [Issues page](https://github.com/demiangomez/GRAVITAS/issues): describe the problem, the steps to reproduce it, and
any error message. The Issues page is public.

## Authors

Franco S. Sobrero, Demián D. Gómez, Kevin Ahlgren and Michael G. Bevis. To cite GRAVITAS, see `CITATION.cff`.

## Use of AI tools

AI tools were used to translate the code from MATLAB to Python and to systematize the tests.
