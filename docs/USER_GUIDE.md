# GRAVITAS user guide

GRAVITAS is a program with a graphical interface that adjusts networks of relative gravity lines tied to absolute gravity (AG) stations. This guide explains how to install it, how to build a project from an empty folder, and how to adjust and validate a network. Section 11 runs the example network included with GRAVITAS from start to end; it is the quickest way to learn the program. This is the guide of the Python version (2.0), which gives the same results as the MATLAB version.

The method is described in Sobrero et al. (2024). The leave-one-out cross-validation of the AG stations follows Sobrero et al. (2024) and Sobrero et al. (2025).

## 1. Installation

GRAVITAS runs on macOS, Windows and Linux. You do not need to have Python or MATLAB.

1. Open the Terminal (macOS, Linux) or PowerShell (Windows).
2. Install `uv`, the program that installs GRAVITAS. Copy the line of your system and press Enter.

   macOS and Linux:

   ```text
   curl -LsSf https://astral.sh/uv/install.sh | sh
   ```

   Windows:

   ```text
   powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
   ```

3. Close the window, open a new one, and install GRAVITAS:

   ```text
   uv tool install --python 3.13 gravitas-adjust
   ```

4. Type `gravitas` to open the program. If the answer is that the command is not found, type `uv tool update-shell`, open a new window and try again. To update it later, type `uv tool upgrade gravitas-adjust`.

If you already use Python (3.11 or later), `pip install gravitas-adjust` does the same.

**Folders.** Make one empty folder for each project; GRAVITAS fills it (Section 2). Your field files (lines, calibration tables) stay in their own folder: GRAVITAS reads them when they are imported and saves what it needs in the project folder.

**Projects of the MATLAB version.** To open them GRAVITAS needs one more package: close GRAVITAS, type `uv tool install --python 3.13 "gravitas-adjust[matlab]"`, start it again and open the folder of the project. (The package is ready to use on Macs with an Apple processor and on Windows and Linux computers with an Intel or AMD processor; on others it needs a C compiler.) GRAVITAS imports it into a new folder next to it, with `_python` at the end of the name, and does not change the MATLAB project.

**Geoid grid.** The free-air and Bouguer anomalies need the EGM2008 geoid grid of NGA (1 x 1 arc-minute). The first time you save a solution GRAVITAS offers to download it (828 MB; it uses 933 MB of disk). It is downloaded only once and checked: it is accepted only when it is identical to the file of NGA. If you already have the file `Und_min1x1_egm2008_isw=82_WGS84_TideFree_SE`, choose it instead.

**Background of the maps.** The maps show the topography of SRTM15+, a global relief model with a grid of 15 arc-seconds (about 460 m) served by NOAA. GRAVITAS downloads it for the region of the project the first time a map is drawn (a few hundred KB; it can take about a minute, and the map can be used meanwhile) and keeps a copy on the computer. If SRTM15+ cannot be downloaded it uses ETOPO1, the 1 arc-minute model of NOAA (Amante and Eakins 2009), from the same server; without an internet connection the map is drawn without relief. To stop GRAVITAS from downloading the relief, set the environment variable `GRAVITAS_NO_DOWNLOAD` to 1. Every map uses the same elevation scale, so a colour means the same elevation in every project: six classes (0, 200, 500, 1000, 2000, 3000 and 6000 m), a light shaded relief lit from the north-west, and the sea in one light blue. Coordinates are in decimal degrees with the hemisphere (83.5°W, 40.2°N). The coast and the borders are from Natural Earth. The buttons above each map and graph zoom, move and save it.

## 2. A new project from an empty folder

A GRAVITAS project is a folder with three items, all required:

- `project.json`: the description of the project, the stations (benchmarks), their coordinates and the AG stations;
- `lines/`: one file per gravity line (`.json`). It is empty in a new project; the line window writes a file each time a line is saved (**Save line**);
- `instruments/`: one file per gravimeter (`.json`) with its calibration curve. Every gravimeter used in the lines must have its file here before its lines are imported (Section 3).

GRAVITAS creates the three items; do not make them by hand.

To create a project, make a new empty folder (for example `Project_1`), press **Set working folder** (the same as **Folders > Set working folder...**), select that folder, answer **Yes** when GRAVITAS offers to create the folder structure, type a description in the project window and press **Save** (Section 11.2). To open an existing project, choose **Folders > Set working folder...** and select its folder. The menus **Instruments**, **Lines** and **Gravity** become active when a project is open.

A new project has no stations: they are created when the first lines are imported. It has no gravimeters either: until one is added, **Lines > Add/Edit gravity line** says that the project has no gravimeter calibrations and where to load them.

**Your work is not lost.**

- A window with changes that were not saved asks before it closes: **Save**, **Don't save** or **Cancel**.
- GRAVITAS copies the changes that are not saved to the folder `recovery` of the project every 10 seconds. If the program or the computer stops suddenly, GRAVITAS offers to recover them the next time you open the project; the project itself does not change until you press Save in the window.
- Every file is written complete or not at all, also when the disk is full. A change that needs several files (new coordinates of a station that is in several lines) is made in all of them or in none.
- The folder `backup` of the project keeps the previous version of each file. If a file is damaged, GRAVITAS names it when it opens the project and offers to use the previous version.
- A project is open in one GRAVITAS at a time (file `in_use.lock`), so two people do not write in the same project of a shared folder.
- If a line was changed and saved in another window (for example **Line Statistics**) after you opened it, GRAVITAS asks before it replaces that version.

**Notifications.** What went well, or is good to know, appears for some seconds at the bottom of the window and does not stop the work. The bell of the main window keeps the notifications until you close GRAVITAS. GRAVITAS opens a message window only for errors, questions and what needs your attention.

**Long work.** While GRAVITAS adjusts, runs a LOOCV, opens or imports a project or downloads a file, a small window shows the progress; press **Cancel**, where there is one, to stop it.

**If something fails.** GRAVITAS writes a log of each session on your computer (**Tools > Open the folder of the session logs**), with the windows and buttons used and the errors. It never holds gravity values, readings or coordinates, but it can hold names of stations and lines. It is not sent anywhere; send the last file to the authors if you want to report a problem.

## 3. Gravimeters and calibration curves

A relative gravimeter gives readings in counter units. GRAVITAS converts them to mGal with the calibration curve of the gravimeter: a table with the cumulative value in mGal at the counter readings 0, 100, 200, ... GRAVITAS interpolates between the table values with a spline.

To add a gravimeter, choose **Instruments > Add/remove/modify instrument**, press **New** (while the list of gravimeters is empty, **Save** is greyed out) and type its name (letters, digits, `-` or `_`, 31 at most, for example `g101`). GRAVITAS creates the gravimeter without calibration values, selects it and says what to do next: type or paste the table in the **Calibration curve** box (one value per line, or separated by spaces or commas) and press **Save**. A gravimeter created with **New** but without its table cannot be used: the import of its lines stops with a message that names it. GRAVITAS checks that:

- every value is a number;
- the table has at least three values;
- the values increase.

It does not create a gravimeter with the name of an existing one (names are kept in lower case).

To remove a gravimeter, select it and press **Remove**. GRAVITAS asks before it deletes the calibration file (`instruments/<gravimeter>.json`); the removal cannot be undone. It does not remove a gravimeter that measured a line saved in the project: the message names those lines, because their adjustment needs the calibration. To change the calibration of such a gravimeter, paste the new table and press **Save**; to remove it, first move the files of its lines out of the `lines` folder of the project. While the list of gravimeters is empty, **Remove** is greyed out.

**One file per gravimeter.** Each gravimeter needs its own file, with the name used in the line files (the sheet names `<gravimeter>-F` and `<gravimeter>-R` of the Excel files, or the gravimeter of the tablet file). If four gravimeters measured the lines, four files are needed, so GRAVITAS knows which gravimeter measured each line.

**From the calibration table.** The calibration table of a LaCoste & Romberg gravimeter gives the value in mGal at the counter readings 0, 100, 200, ... If the table has other columns (for example the counter reading or an interval factor), copy only the column of values in mGal, from the reading 0 onwards, and paste it in the **Calibration curve** box.

**Scintrex CG-5 and CG-6.** These gravimeters give readings in mGal, so their scale factor is 1 and their table is 0, 100, 200, ..., 7000. The file `gravitas_example/scintrex_unit_calibration.txt` holds this table: paste it for each Scintrex gravimeter, each one with its own name (for example `cg6_1234`). A table of ones is refused, because the values must increase.

A reading outside the range of the table (for example above 7000 counter units for a table of 71 values) stops the import of the line with a message that names the range.

## 4. Importing gravity lines

A gravity line is a survey between stations, usually measured forward and then in reverse by one or more gravimeters, with three readings at each station. GRAVITAS imports a line from an Excel file or from the file exported by the field tablet (Log4G). One file holds one line.

**Excel format.** One sheet per gravimeter and direction, named `<gravimeter>-F` (forward) or `<gravimeter>-R` (reverse), for example `g101-F`. Each row is one observation, with the columns:

| Column | Content |
|---|---|
| 1 | station name (4 characters) |
| 2 | time, `yyyy-mm-dd HH:MM` in UTC |
| 3, 4 | latitude and longitude (degrees) |
| 5, 6, 7 | the three readings (counter units) |
| 8 | vertical offset (m): vertical distance between the point of the gravity measurement and the station marker where the latitude, longitude and height are determined; negative when the marker is above the gravity measurement point (for example: -2 m when the gravimeter is on the ground next to a 2 m high GNSS station; +0.3 m when the marker is buried 0.3 m below the ground; 0 when the coordinates come from a GNSS antenna on a pole or tripod, reduced to the ground); Sobrero et al. (2024), Supplementary Information |

GRAVITAS keeps one vertical offset per station: the one of the first sheet, in the order of the file, where the station first appears. If another gravimeter measured at a different height at the same station, the import warns and GRAVITAS uses the stored offset.

A first row with text (a header) is skipped with a warning. Write the time as text in the format above: a time written as day/month (for example `02/03/2026 13:00`) is rejected, because day and month could be swapped.

**Tablet format (Log4G).** The file has a sheet `LINE-STRUCT` and one sheet per tablet line, gravimeter and direction. When the file is loaded with **Load file from tablet**, a window lists the tablet lines in the file; tick the lines to load (Section 11.5).

**What GRAVITAS checks.** The whole file is read before anything is imported. A file with an error is not imported, and the message names the sheet and row: a sheet name that is not `<gravimeter>-F` or `<gravimeter>-R`, a missing or non-numeric reading, a time in another format, coordinates out of range, a station name that is not 4 characters long, or a reading outside the calibration range.

Which stations and gravimeters enter a line is your choice. Look at the graphs of the line window (deltas and residuals, raw readings, times) before you save the line.

A line with only two stations (or a one-way line with a single re-occupation) has zero residuals, so it adds no information on the precision of the gravimeter.

**Changes by hand.** Type in the table to correct a reading or an offset; the readings of the same row that are still 0 take the same value (with the Shift key, all the following ones do). To replace a station or to change a time (UTC), click its cell with the right button of the mouse. Untick **Active?** to leave an observation out. Changes are written to the project only with **Save line**.

The line window also lets you insert and delete observations, clone a gravimeter, copy a leg and flip it (**Copy and flip**), and plot the deltas, residuals, raw readings and times of each gravimeter.

## 5. Stations, coordinates and heights

The stations are created from the lines, with the latitude and longitude of the line files. Their heights come from GNSS. **The heights are ellipsoidal heights (WGS84)**, not heights above sea level; the free-air and Bouguer anomalies are computed with the geoid undulation of EGM2008.

There are three ways to enter or correct coordinates:

- **Lines > Benchmarks > Add/Edit/Remove benchmarks...**: edit one station. Type latitude, longitude and height (or geocentric X, Y, Z) and press **Save and Exit** to write the change to the database and to every line that uses the station. GRAVITAS rejects text and values out of range and shows the stored values again.
- **Tools > Update station coordinates from a text file (X, Y, Z)...**, or the button **Station coordinates** of the main window: update many stations at once (Section 10).
- **Load CSRS-PPP results...**, in the same window: takes the coordinates from the results of the CSRS-PPP online service of Natural Resources Canada. Choose the `.zip` files as the service sends them (or the `.sum` file inside each one). One file is used for the selected station. With several files, each one goes to the station whose name is the marker of the observations or the name of the file. GRAVITAS shows how much each station moves and asks before it uses the coordinates. It leaves out, and names, the results that match no station, two results of the same station, and those more than 2 km away from the station.

  The frame (for example IGS20) and the epoch of the coordinates are kept with the station. GRAVITAS gives a notification when the stations have coordinates in different frames, or of epochs more than one year apart. Use the same frame for all of them if you can; a difference of 1 cm in the height is 0.003 mGal in the gravity (free-air gradient, 0.3086 mGal/m).

A station can be deleted only when no line uses it. **Lines > Benchmarks > Output benchmarks with no height** writes a KML file with the stations with no ellipsoidal height.

A station created from a line has no ellipsoidal height until you enter it: its **Height** box is empty. A height of 0 m is a height like any other: type 0 for it. In projects of MATLAB GRAVITAS and of earlier versions, a height of exactly 0 is read as no height; type it again if it is real.

## 6. Absolute gravity stations

The AG stations fix the level of the network. Choose **Gravity > Absolute gravity points**, select a station in **Available Gravity Benchmarks**, press **Add as Absolute Benchmark**, and type its absolute gravity and uncertainty, both in mGal (Section 11.7). Press **Save value** after each station, and **Save** at the bottom of the window at the end.

Before an adjustment GRAVITAS checks that:

- at least one AG station is active;
- every AG station is a station of the project (names must match exactly, including capitals);
- every AG station has a value and an uncertainty;
- the values are surface gravity in mGal (between 974755 and 983718 mGal), so that a value in m/s² (for example 9.79812345 instead of 979812.345) is rejected.

An uncertainty above 0.1 mGal gives a warning: AG uncertainties are usually a few microGal (0.002 mGal), so a larger value is often a unit error.

## 7. Network adjustment

Choose **Gravity > Adjustment > Adjust...**. The adjustment window lists the AG stations and the lines; double-click an item to switch it off or on. Press **Adjust Network** to adjust the active lines with the active AG stations.

GRAVITAS combines the gravity differences of all lines and gravimeters with the AG values in a least-squares adjustment (Sobrero et al. 2024). The a priori uncertainty of each gravimeter is the standard deviation of its line residuals. Observations with residuals larger than 2.5 times their uncertainty are down-weighted and the adjustment is repeated, up to 10 times, until the chi-square test passes.

The **Adjustment Statistics** panel shows the variance of unit weight, the result of the chi-square test (with the degrees of freedom and the number of iterations), the standard deviation of the residuals with and without the outliers, and the a priori (A) and a posteriori (P) uncertainty of each gravimeter. **Outlier information** lists the observations that the adjustment left out (residual larger than 2.5 times its standard deviation); the map draws each of them in red (positive residual) or blue (negative residual).

GRAVITAS stops with a message when:

- no AG station is active, or an AG station is not in the project or has a value in the wrong units (Section 6);
- the network has no redundancy (degrees of freedom 0), so the uncertainties cannot be estimated;
- the a priori uncertainty of a gravimeter cannot be estimated (a gravimeter used only in lines without redundancy).

It adjusts the network and lists warnings when:

- part of the network is not tied to any active AG station (its stations get no gravity value);
- the chi-square test does not pass after 10 iterations;
- an AG uncertainty is above 0.1 mGal.

**View Solution** shows a table with the adjusted gravity. **Output Result** saves it (Section 9).

## 8. Leave-one-out cross-validation (LOOCV)

The leave-one-out cross-validation (LOOCV) checks each AG station against the rest of the network. GRAVITAS removes one AG station from the constraints, adjusts the network again, and compares the adjusted gravity at that station with its AG value. The residual is $r = g_{AG} - g_{est}$, where $g_{AG}$ is the AG value and $g_{est}$ the adjusted gravity, and its uncertainty is $\sigma = \sqrt{\sigma_{AG}^2 + \sigma_{est}^2}$, where $\sigma_{AG}$ and $\sigma_{est}$ are their uncertainties. A station passes when $|r| \le 2\sigma$ (95 % interval). A residual outside this interval points to a problem in the lines that tie the station to the network (Sobrero et al. 2024, 2025).

Press **Leave-one-out validation (LOOCV)...** in the adjustment window. GRAVITAS runs the LOOCV at once with the active lines and AG stations; a progress bar shows each run, and **Cancel** stops it. If the LOOCV cannot be done (for example with fewer than two active AG stations), a message says why. When it ends, GRAVITAS asks where to save the table (CSV); a figure (PNG) with the same name is saved next to it, with the residual of every AG station and its 95 % interval, and a box plot of the residuals (Section 11.9). If you cancel, the figure is still shown.

**Runs.** The LOOCV adjusts the network once for each active AG station, each time without that station as a constraint. Each of these adjustments is a *run* (in the cross-validation literature, a *fold*). With *n* active AG stations there are *n* runs. With only two AG stations, both runs test the same gravity difference between them, so the LOOCV gives a single independent check.

**Stations that cannot be estimated.** A station that has no other active AG station in its part of the network cannot be estimated in its run. It is marked as *n/e* (not estimable) in the figure, the column `estimable` of the table is 0 and the column `note` says why, and it is not counted as a failure.

**Changes for some runs (from Python).** To find which line disturbs a station, you can switch off lines or observations only in the run where that station is left out. Write a CSV file with the columns `station,line,instrument,benchmark`:

```text
station,line,instrument,benchmark
nd03,nd02-nd03-2026-03-03,,
nd05,nd04-nd05-2026-03-05,g102,sy11
nd05,nd04-nd05-2026-03-05,*,sy12
```

An empty instrument switches off the whole line in that run; a gravimeter name (or `*` for every gravimeter) switches off only the observations of that station in that line. Then run these lines in Python (with `uv run --with gravitas-adjust python`):

```python
from gravitas_adjust.core.loocv import loocv, read_fold_changes
from gravitas_adjust.gui.adjust import write_loocv
from gravitas_adjust.io.project import Project

project = Project.open("Project_1")
changes = read_fold_changes("changes.csv")
results = loocv(project.lines, project.stations, project.ag_stations, fold_changes=changes)
write_loocv("loocv_results.csv", results)
```

This uses every line and every AG station of the project. Every change is written in the column `changes` of the table, and runs with changes are marked with an asterisk in the figure.

## 9. Saving the solution

Press **Output Result** in the adjustment window, choose the output file with the **...** button and press **Save** (Section 11.10). GRAVITAS computes the geoid undulation of every station with EGM2008 and writes a text file with one row per station: number, station, latitude and longitude (degrees), ellipsoidal height (m), gravity (mGal), uncertainty (mGal), free-air anomaly (mGal), Bouguer anomaly (mGal) and geoid undulation (m).

The options of the save window leave out the stations with an uncertainty equal to or above a threshold (1 mGal by default), with no ellipsoidal height, or without adjusted gravity, and sort the stations by name or by decreasing uncertainty. **Save KML** writes the stations for Google Earth.

GRAVITAS writes nothing, and explains why, when a station has no latitude or longitude, or when it does not have the geoid grid.

**Geoid grid.** The first time, GRAVITAS offers to download the EGM2008 grid (828 MB; it needs 1.8 GB free while it works and uses 933 MB later). If the internet fails, GRAVITAS waits and goes on from where it stopped; if you cancel or close the program, the next download also goes on from there.

## 10. Tools: comparing solutions and updating coordinates

**Compare two solutions.** **Tools > Compare two solutions...** opens a window to compare two solution files of GRAVITAS, usually two consecutive solutions of a network. Select the old and the new file and press **Compare**. GRAVITAS pairs the stations by name, so the files may list them in any order. It shows:

- the stations missing in the new solution and the stations added;
- the gravity difference old minus new: mean, RMS, minimum and maximum, with the station where they occur;
- the stations whose gravity changed by more than a threshold (0.5 mGal by default);
- the mean, minimum and maximum uncertainty of each solution.

**Figures** draws a histogram and a map of the gravity differences, the differences of gravity, uncertainty and anomalies station by station, and maps of the uncertainty of both solutions. The differences use the stations present in both solutions; the two uncertainty maps show every station of each solution, with the same map extent and colour scale, so you can see how the network grew or shrank. **Save table...** writes the differences of every station to a CSV file.

**Update station coordinates from a text file (X, Y, Z).** **Tools > Update station coordinates from a text file (X, Y, Z)...**, or the button **Station coordinates** of the main window, updates many stations at once, for example after a GNSS campaign. A window shows how the file must be; press **Choose file...** to select it. Load the lines first: the stations of the project are created from them.

The file must have one station per line, with columns separated by spaces: station name in column 1 and geocentric X, Y, Z (m) in columns 3, 4 and 5 (other columns are ignored):

```text
sy05 2026 614765.6760 -4841473.3168 4093095.7842
```

- The file has no header. If one line has an error, the whole file is rejected and the message gives the number of the line.
- Column 2 must be there, but it is not read. It can be, for example, the year.
- Capital and small letters are the same in the names: SY05 is the station sy05.

GRAVITAS compares the file with the project and lists what it will do before it changes anything:

- only the stations with no ellipsoidal height are updated; the others are not changed;
- a station whose new position is more than 2 km from its position in the project is not changed (it is probably another station with a similar name);
- a name that is not in the project is reported with the closest station of the project (a possible misspelling);
- a station repeated in the file is used once.

If you accept, the new coordinates are saved in the database and in every line that uses each station, and the tide correction of those lines is computed again with the new positions.

## 11. Running the example network

The command `gravitas --example gravitas_example` makes the folder `gravitas_example`, with a small network made with known gravity values, so you can check every result. It has 60 stations, 16 lines and 5 AG stations (nd01, nd03, nd05, nd08 and nd10), measured with three gravimeters (g101, g102 and g103). The lines form four closed loops, and three hanging lines (nd02-sy47, nd03-sy25 and nd08-sy50) end at a station that no other line reaches. The network covers about 180 km from north to south and 145 km from east to west. Eight lines are Excel files and eight are files from the field tablet (Log4G). The values are invented: the network is placed near Columbus, Ohio, but it is not a real survey.

| File or folder | What it is |
|---|---|
| `instruments/` | calibration tables of the three gravimeters (text files) |
| `lines_excel/` | eight lines in the Excel format |
| `lines_log4g/` | eight lines in the tablet (Log4G) format |
| `station_coordinates_gnss.txt` | GNSS coordinates of the 60 stations (geocentric X, Y, Z) |
| `absolute_gravity_stations.csv` | AG value and uncertainty of the 5 AG stations |
| `expected_solution.txt` | the solution you should obtain |
| `true_gravity.csv` | the gravity values used to make the readings |
| `all_observations.csv` | every reading of the network in one table |
| `scintrex_unit_calibration.txt` | table of any Scintrex gravimeter (not used in the example) |

Before you start, install GRAVITAS as explained in Section 1. The steps below take about 25 minutes.

### 11.1 Start GRAVITAS

In the Terminal or PowerShell, go to the folder where you want the example and type:

```text
gravitas --example gravitas_example
gravitas
```

The main window opens with no working folder (Fig. 1). The working folder is the folder of your computer where GRAVITAS saves a project: its lines, gravimeters, stations and AG values. The panel at the top shows the folder and what the project holds. The large buttons open the same windows as the menus, in the order of the work; those that need a project are greyed out until a working folder is set.

![Main window of GRAVITAS before a project is opened.](user_guide_images/01_main_window_start.png){width=60%}

### 11.2 Create the project

1. Make a new empty folder for the project, `example_project`, next to `gravitas_example`. The files of `gravitas_example` stay where they are: GRAVITAS reads them in the next steps.
2. In the main window, press **Set working folder** (the same as **Folders > Set working folder...**) and select that folder.
3. GRAVITAS does not find a project there and asks whether to create the folder structure. Answer **Yes**.
4. The project window opens (Fig. 2). Type a description, for example `GRAVITAS example network`, and press **Save**. The window closes.

![Project window of a new project.](user_guide_images/02_project_window.png){width=70%}

The main window now shows the working folder (Fig. 3; the description of the project appears when the mouse is over it), and the menus **Instruments**, **Lines** and **Gravity** and the large buttons are active. The four numbers count the gravimeters, lines, stations and AG stations saved in the project. GRAVITAS created the folders `lines` and `instruments` and the file `project.json` inside `example_project`.

![Main window with the example project open.](user_guide_images/03_main_window_project_open.png){width=60%}

### 11.3 Add the calibration curves

1. Choose **Instruments > Add/remove/modify instrument**, press **New** and type `g101`.
2. Open the file `gravitas_example/instruments/g101.txt` with a text editor, copy all its values, paste them in the **Calibration curve** box and press **Save** (Fig. 4). The table is the cumulative value in mGal at counter readings 0, 100, 200, ...
3. Repeat for g102 and g103.

![Instrument window with the calibration curve of g101.](user_guide_images/04_instruments_window.png){width=70%}

### 11.4 Import the Excel lines

1. Choose **Lines > Add/Edit gravity line...**.
2. Press **Load from XLSX** and select the file `nd01-nd02-2026-03-02.xlsx` in `gravitas_example/lines_excel`.
3. Click g101 in the **Instrument** list and **Forward** in the **Direction** list to see the readings and the line adjustment (Fig. 5).
4. Press **Save line**. GRAVITAS writes `nd01-nd02-2026-03-02.json` in `example_project/lines`.
5. Press **New line** and repeat steps 2 to 4 for the other seven files of `lines_excel`.

![Line window after loading line nd01-nd02 (gravimeter g101, forward direction).](user_guide_images/05_line_window_excel_loaded.png)

### 11.5 Import the tablet lines

1. In the line window, press **Load file from tablet** and select the file `nd01-nd04-2026-03-08.xlsx` in `gravitas_example/lines_log4g`.
2. A window lists the tablet lines in the file, one per gravimeter (Fig. 6). Lines shown in green can be loaded together. Tick the three lines in the **Load** column and press **Load**.
3. Check the line as in Section 11.4 (Fig. 7) and press **Save line**.
4. Press **New line** and repeat for the other seven files of `lines_log4g`.

![Selection of the tablet lines of one file.](user_guide_images/06_tablet_line_selection.png){width=70%}

![Line window after loading the tablet file of line nd01-nd04.](user_guide_images/07_line_window_tablet_loaded.png)

The folder `example_project/lines` now has 16 files.

### 11.6 Load the station heights

The line files carry the latitude and longitude of each station but no height. The heights come from the GNSS file:

1. Press **Station coordinates** in the main window, then **Choose file...**, and select `gravitas_example/station_coordinates_gnss.txt`.
2. GRAVITAS compares the file with the project and lists what it will change: 60 stations to update. Press **Update 60 stations**.
3. A notification at the bottom of the window confirms the update (Fig. 8), and the bell at the top keeps it. The new coordinates are saved in `project.json` and in every line that uses each station.

![Notification after the coordinate update.](user_guide_images/08_coordinates_updated.png){width=60%}

The heights are ellipsoidal heights (WGS84), the heights given by GNSS.

### 11.7 Enter the AG stations

1. Choose **Gravity > Absolute gravity points**.
2. In **Available Gravity Benchmarks**, select nd01 and press **Add as Absolute Benchmark**.
3. Select nd01 in **Absolute Gravity Benchmarks**, type its value and uncertainty from `absolute_gravity_stations.csv` (980114.458 and 0.002 mGal), and press **Save value**.
4. Repeat for nd03 (980095.777 mGal), nd05 (980056.505 mGal), nd08 (980007.416 mGal) and nd10 (980133.691 mGal), all with 0.002 mGal (Fig. 9).
5. Press **Save** at the bottom of the window to write the AG stations to the project, and close the window.

![Absolute gravity window with the five AG stations of the example.](user_guide_images/09_absolute_gravity_window.png)

### 11.8 Adjust the network

Choose **Gravity > Adjustment > Adjust...** and press **Adjust Network**. The map shows the lines, the AG stations (triangles) and the observations that the adjustment left out, in red or blue (Fig. 10). The **Adjustment Statistics** panel should show:

- variance of unit weight 0.962;
- chi-square test: passed (134 degrees of freedom, 1 iteration);
- a priori uncertainty of the gravimeters: g101 0.015 mGal, g102 0.025 mGal, g103 0.032 mGal.

![Adjustment window after Adjust Network.](user_guide_images/10_adjust_window_after_adjust.png)

### 11.9 Validate the AG stations (LOOCV)

Press **Leave-one-out validation (LOOCV)...**. GRAVITAS removes each AG station from the constraints in turn, adjusts the network again, and compares the adjusted gravity at that station with its AG value. Save the table when asked; a figure with the same name is saved next to it (Fig. 11). The residuals (AG value minus adjusted gravity) should be:

| AG station | Residual (mGal) | 2 sigma (mGal) |
|---|---|---|
| nd01 | +0.005 | 0.028 |
| nd03 | −0.013 | 0.041 |
| nd05 | +0.010 | 0.031 |
| nd08 | −0.014 | 0.041 |
| nd10 | −0.002 | 0.038 |

The five residuals are inside their 95 % interval.

![LOOCV figure of the example: residual of each AG station with its 95 % interval, and box plot of the residuals.](user_guide_images/11_loocv_figure.png)

### 11.10 Save the solution

Press **Output Result**. In the save window (Fig. 12), press the **...** button to choose the output file, for example `example_solution.txt`, keep the default options and press **Save**. GRAVITAS computes the geoid undulation of each station with EGM2008 and writes the gravity, uncertainty, free-air and Bouguer anomalies of the 60 stations. With the default options, stations with an uncertainty of 1 mGal or more, with no ellipsoidal height, or without adjusted gravity are left out of the file; none of the example stations is in these groups.

![Window to save the solution.](user_guide_images/12_save_solution_window.png){width=70%}

### 11.11 Check your result

Choose **Tools > Compare two solutions...**. Select `gravitas_example/expected_solution.txt` as the old solution and your `example_solution.txt` as the new one, and press **Compare**. All 60 stations should be in both files, with gravity differences of 0.000 mGal and the same uncertainties (Fig. 13).

![Comparison of two solutions of the example.](user_guide_images/13_compare_solutions_window.png)

If you get these numbers, GRAVITAS is installed and working.

## 12. Messages and what to do

When a file is loaded, GRAVITAS shows one box with the points to check, grouped by type under numbered headings: the first line says what happened to the measurements of the file (loaded or not loaded), and each heading says what is compared with what. After an adjustment, a box says in plain sentences what the adjustment left out (stations not tied to an AG station) and whether the chi-square test passed. Which stations and gravimeters enter a line is your choice; GRAVITAS does not check it: look at the delta and time plots of the line window when you load it. The table lists the headings and the other messages.

| Message or heading (beginning) | Cause | What to do |
|---|---|---|
| There are no gravimeter calibrations in this project | `instruments/` is empty (a new project) | load the calibration of every gravimeter used in the lines (Section 3) |
| There is no calibration file for gravimeter ... (or: There are no calibration files for gravimeters ...), used in the line you are trying to load | a gravimeter of the line has no calibration file | load it in the instrument window, with the name used in the line file (Section 3) |
| The calibration file of gravimeter ... has no calibration values | the gravimeter was created with **New**, but its table was not pasted and saved | paste the table and press **Save** (Section 3) |
| The file you are loading was measured on a different date from the line already in this window | a file of another day was loaded into a line window that already holds a line | if it is another survey, close the window without saving and load each file in a new line |
| ... measurements of the file you are loading were not added | all the gravimeters of a line must measure the same stations (rule of the original GRAVITAS) | load the file as a separate line if it is another survey |
| The calibration was not saved because ... is not a number | text in the table | paste only the column of values in mGal (Section 3) |
| The calibration was not saved: value ... is not larger than value ... | a table of ones, or values in the wrong order | paste the values in mGal; for a Scintrex, the table 0, 100, ..., 7000 (Section 3) |
| Gravimeter ... was not removed, because these saved lines were measured with it | a line saved in the project uses the gravimeter | change its calibration with **Save**, or move the files of those lines out of the `lines` folder first (Section 3) |
| Offsets in the file you are loading differ from the offsets stored in the project | the station already has an offset (one per station, from the first sheet where it appeared; Section 4) | check the offsets in the field records; GRAVITAS uses the stored one |
| Coordinates in the file you are loading differ from the coordinates stored in the project | the station already has coordinates from another line | check them; GRAVITAS uses the stored ones (Section 5) |
| Sheet names that GRAVITAS does not recognize | a sheet name is not `<gravimeter>-F` or `<gravimeter>-R` | rename the sheet (Section 4) |
| Times that are not text in the format yyyy-mm-dd HH:MM (UTC) | the time is written in another format | write the time as text in that format |
| Readings that are missing, are not numbers, or are all 0 | an empty or text cell in a reading column | complete the reading |
| Readings in the file you are loading that are outside the calibration table of their gravimeter | a reading beyond the calibration table, or the wrong gravimeter name | check the reading, the gravimeter and its table (Section 3) |
| There are no absolute gravity (AG) stations in this project | no AG station was entered | add one with Gravity > Absolute gravity points, then open the adjustment window again (Section 6) |
| All the absolute gravity (AG) stations are switched off | every AG station was switched off in the adjustment window | double-click one in Toggle enable/disable AG station |
| AG station(s) not found among the stations of the project | the AG name differs from the station name (often capitals) | correct the name in the absolute gravity window |
| AG value(s) outside the range of surface gravity in mGal | the value is in m/s² or has a typing error | enter the value in mGal |
| The network has no redundancy | every gravity difference is needed to reach a station | add lines that close loops, gravimeters or AG stations |
| The a priori uncertainty of gravimeter ... cannot be estimated | the gravimeter is used only in lines without redundancy | add lines for that gravimeter or switch off its lines |
| ... station(s) (...) were left out because they are not tied to any active AG station | part of the network has no AG station | add an AG station in that part, or accept that it is left out |
| The adjustment did not pass the chi-square test | large residuals remain after 10 iterations | check the outliers and the lines with large residuals |
| Geoid model needed | the EGM2008 grid is not on this computer | press **Download**, or choose the file (Section 1) |
| The map is drawn without relief (message 'No relief on the map') | the elevation data of the map area could not be downloaded (no internet) and there is no saved copy of that area | connect to the internet and open the window again: the relief is downloaded once and kept on the computer |
| The geoid grid could not be downloaded | the internet failed for several minutes | try again: the download goes on from where it stopped, or choose the file (Section 9) |
| The download needs ... GB free on this computer | the disk is almost full | free some space and save the solution again |
| Latitude or longitude missing or out of range for: ... | a station without coordinates | correct them in the station window (Section 5) |
| LOOCV needs at least two AG stations | only one AG station is active | add or switch on AG stations |
| Changes not saved | you are closing a window with changes | **Save**, **Don't save**, or **Cancel** to stay in the window (Section 2) |
| Work that was not saved | the last session did not end well | **Recover** opens the changes in their window; check them and press Save there (Section 2) |
| ... the file cannot be read now | another program is using the file, or its disk or cloud folder does not answer | wait a moment and open the project again; the file is not damaged |
| Damaged project files | a file of the project cannot be read | use the previous version that GRAVITAS offers, or put back your own copy (Section 2) |
| The project ... is open in GRAVITAS on the computer ... | another person, or another window of the program, has the project open | close it there first (Section 2) |
| Line ... was changed and saved in another window | the same line was open in two windows | **Cancel** keeps the version saved in the project; **Save this one** replaces it (Section 2) |
| The project changed (notification) | the project changed after the adjustment window was opened | close the adjustment window and open it again |
| ... is not a usable CSRS-PPP result | the file is not a result of the service, is incomplete, or is a kinematic solution | choose the `.zip` that the service sends, or process the station again in static mode (Section 5) |
| Coordinates in different frames or epochs (notification) | the stations have results of CSRS-PPP in different frames, or of different years | process the older observations again if you need all of them in one frame (Section 5) |

## References

Amante C, Eakins BW (2009) ETOPO1 1 Arc-Minute Global Relief Model: Procedures, Data Sources and Analysis. NOAA Technical Memorandum NESDIS NGDC-24. Data set: NOAA National Geophysical Data Center (2009) ETOPO1 1 Arc-Minute Global Relief Model. <https://doi.org/10.7289/V5C8276M>

Sobrero FS, Ahlgren K, Bevis MG, Gómez DD, Heck J, Echalar A, Caccamise DJ, Kendrick E, Montenegro P, Batistti A, Contreras Choque L, Catari JC, Tinta Sallico R, Guerra Trigo H (2024) A robust approach to terrestrial relative gravity measurements and adjustment of gravity networks. Journal of Geodesy 98:86. <https://doi.org/10.1007/s00190-024-01891-w>

Sobrero FS, Bevis MG, Gómez DD, Echalar A, Montenegro P, Kendrick E, Batistti A, Choque L, Catari J, Yucra Saavedra E, Manrique López D, Franco Prieto C (2025) Building a large-scale surface gravity network in Colombia using highly redundant measurements. Journal of Geodetic Science 15(1):20250187. <https://doi.org/10.1515/jogs-2025-0187>
