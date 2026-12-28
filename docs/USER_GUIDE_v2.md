# GRAVITAS user guide

GRAVITAS adjusts relative gravity lines and absolute gravity (AG) stations into a gravity network. This guide follows the order of the work. The green boxes build an example network, so you can learn the program and check every result.

## Contents

**Get started**: install and look around

- [1. Install GRAVITAS](#1-install-gravitas)
- [2. The main window](#2-the-main-window)

**Build and adjust a network**: one section for each step

- [3. Create a project](#3-create-a-project)
- [4. Enter the gravimeters](#4-enter-the-gravimeters)
- [5. Import the gravity lines](#5-import-the-gravity-lines)
- [6. Load the station coordinates](#6-load-the-station-coordinates)
- [7. Enter the absolute gravity stations](#7-enter-the-absolute-gravity-stations)
- [8. Adjust the network](#8-adjust-the-network)
- [9. Validate the AG stations (LOOCV)](#9-validate-the-ag-stations-loocv)
- [10. Save the solution](#10-save-the-solution)

**Check and correct**: tools for a project that already has lines

- [11. Line statistics](#11-line-statistics)
- [12. Benchmarks](#12-benchmarks)
- [13. Compare two solutions](#13-compare-two-solutions)

**Appendices**: look here only when you need it

- [A. File formats](#a-file-formats)
- [B. Messages and what to do](#b-messages-and-what-to-do)
- [C. Recovery, backups and shared projects](#c-recovery-backups-and-shared-projects)
- [D. Projects of the MATLAB version](#d-projects-of-the-matlab-version)
- [E. Maps, geoid grid and LOOCV from Python](#e-maps-geoid-grid-and-loocv-from-python)
- [References](#references)

## 1. Install GRAVITAS

GRAVITAS runs on macOS, Windows and Linux. You do not need Python or MATLAB.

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

3. Close that window, open a new one and install GRAVITAS:

   ```text
   uv tool install --python 3.13 gravitas-adjust
   ```

4. Open the program:

   ```text
   gravitas
   ```

> [!NOTE]
> If the command `gravitas` is not found, type `uv tool update-shell`, open a new window and try again. To update GRAVITAS later, type `uv tool upgrade gravitas-adjust`.

> [!TIP]
> **Get the example network.** Close GRAVITAS, go to the folder where you want the example, and type:
>
> ```text
> gravitas --example gravitas_example
> gravitas
> ```
>
> The folder `gravitas_example` has the field files of a small network. It has 60 stations, 16 lines and 5 AG stations, measured with three gravimeters. The gravity values are invented.

## 2. The main window

Everything starts here. The numbers show the order of the work in a new project.

![Main window with the example project open.](user_guide_v2_images/01_main_window.png)

1. **Set working folder**: create a project or open one ([Section 3](#3-create-a-project)).
2. **Gravimeters**: enter the calibration table of each gravimeter ([Section 4](#4-enter-the-gravimeters)).
3. **Gravity lines**: import the field files ([Section 5](#5-import-the-gravity-lines)).
4. **Station coordinates**: load the ellipsoidal heights from a GNSS file ([Section 6](#6-load-the-station-coordinates)).
5. **Absolute gravity**: enter the values of the AG stations ([Section 7](#7-enter-the-absolute-gravity-stations)).
6. **Network adjustment**: adjust, validate and save the solution ([Sections 8](#8-adjust-the-network), [9](#9-validate-the-ag-stations-loocv) and [10](#10-save-the-solution)).

The other three buttons are for checks and corrections ([Sections 11](#11-line-statistics), [12](#12-benchmarks) and [13](#13-compare-two-solutions)). The same windows are in the menus.

> [!NOTE]
> All the buttons except **Compare two solutions** are greyed out until you set a working folder. The bell at the top keeps the notifications of the session.

## 3. Create a project

A project is a folder that GRAVITAS fills with your gravimeters, lines, stations and AG values. Use one folder for each network.

1. Make a new empty folder. Keep your field files in another one.
2. Press **Set working folder** in the main window and select the empty folder.
3. GRAVITAS asks whether to create the folder structure. Answer **Yes**.
4. Type a description and press **Save**.

![Description of a new project.](user_guide_v2_images/02_project_window.png)

To open a project later, press **Set working folder** and select its folder.

> [!IMPORTANT]
> GRAVITAS saves the stations, lines and calibration tables of the project in the files of this folder, and reads these files each time you open the project. If you edit the files by hand, or rename `project.json` or the folders, GRAVITAS may not be able to open the project. To copy a project or a line, see [Appendix C](#c-recovery-backups-and-shared-projects).

> [!TIP]
> **Example.** Make an empty folder `example_project` next to `gravitas_example`, and create the project there with the description `GRAVITAS example network`.

## 4. Enter the gravimeters

GRAVITAS converts the readings to mGal with the calibration table of each gravimeter. Enter all the gravimeters before you import their lines.

Press **Gravimeters** in the main window.

![Gravimeters window with the calibration of g101.](user_guide_v2_images/03_gravimeters_window.png)

1. **New**: type the name of the gravimeter.
2. **Instrument**: the new gravimeter is selected in this list.
3. **Calibration curve**: paste the values in mGal at the counter readings 0, 100, 200, and so on. Leave out the other columns of the table.
4. **Save**: store the table. Repeat for each gravimeter.

> [!IMPORTANT]
> The name must be the one used in the line files, for example `g101`.

**Scintrex CG-5 and CG-6.** These gravimeters give readings in mGal. Paste the table of the file `gravitas_example/scintrex_unit_calibration.txt` (0, 100, 200, up to 7000).

To change the calibration of a gravimeter, select the gravimeter, paste the new table and press **Save**. If the project has saved lines measured with this gravimeter, GRAVITAS will ask you if you want to update these lines with the new calibration.

If you accept, the gravity differences of these lines will change, and you cannot undo this change. Repeat the network adjustment after the update. If you press **Cancel**, the new calibration will not be saved and the lines will not change.

**Remove** deletes the selected gravimeter. A gravimeter used in a saved line cannot be removed.

> [!TIP]
> **Example.** Add `g101`, `g102` and `g103`. Open each file of `gravitas_example/instruments` with a text editor, copy all its values and paste them. The main window then shows 3 gravimeters.

## 5. Import the gravity lines

A gravity line is a survey between stations, measured with one or more gravimeters, usually forward and in reverse. GRAVITAS reads Excel files and files of the field tablet (Log4G).

> [!IMPORTANT]
> Times must be in **UTC**. GRAVITAS computes the tide correction with them.

### Load, check and save a line

Press **Gravity lines** in the main window.

![Gravity line window with a line loaded from Excel.](user_guide_v2_images/04_gravity_line_window.png)

1. **Load from XLSX**: choose an Excel file, or
2. **Load file from tablet**: choose a tablet file and tick the lines to load (see below).
3. **Instrument**: select a gravimeter. The gravimeters of this line are in red.
4. **Direction**: select **Forward** or **Reverse**.
5. **Table of readings**: type in a cell to correct it. Untick **Active?** to leave an observation out.
6. **Graph**: look for large residuals. They can come from a wrong reading.
7. **Save line**: write the line to the project.
8. **New line**: empty the window before you load the next file.

> [!TIP]
> **Example.** Load, save and press **New line** for each of the eight files of `gravitas_example/lines_excel`. Then do the same with the eight files of `gravitas_example/lines_log4g`, with **Load file from tablet**. The main window then shows 16 gravity lines and 60 stations.

### Lines from the tablet

A tablet file lists the line once for each gravimeter. Tick the rows in the column **Load** and press the button **Load**. Only the green rows can be loaded.

![Lines of a tablet file.](user_guide_v2_images/05_tablet_lines_window.png)

### Correct a saved line

**Open line** opens a line of the project. Press **Save line** after your changes.

| To | Do this |
|---|---|
| Change a time or replace a station | Right-click its cell in the table |
| Add or delete a reading | **Insert Observation** or **Delete Observation** |
| Make the reverse line from the forward one | **Copy and flip** |
| Copy the readings to another gravimeter | **Clone instrument** |
| See the readings or the times in the graph | **Raw observations** or **Line times** |

### If the file is not loaded

GRAVITAS reads the whole file before it imports anything. If something is wrong, a message says what and where. The usual causes are:

| Cause | What to do |
|---|---|
| The gravimeter has no calibration table | Enter it first ([Section 4](#4-enter-the-gravimeters)) |
| A time is not written as `yyyy-mm-dd HH:MM` | Write it in that format, in UTC |
| A sheet is not named `<gravimeter>-F` or `<gravimeter>-R` | Rename it, for example `g101-F` |

The columns of the Excel file are in [Appendix A](#a-file-formats).

## 6. Load the station coordinates

The lines create the stations, with latitude and longitude but no height. The heights come from GNSS.

> [!IMPORTANT]
> Heights are **ellipsoidal heights (WGS84)**, not heights above sea level.

Press **Station coordinates** in the main window. The window says how many stations have no ellipsoidal height and shows how the file must be.

![Station coordinates window.](user_guide_v2_images/06_station_coordinates_window.png)

1. Press **Choose file...** and select the text file.
2. Read the list of changes. Nothing has changed yet.
3. Press the button that updates the stations, or **Cancel**.

GRAVITAS updates only the stations with no ellipsoidal height. It leaves out a station that would move more than 2 km, because the name is probably wrong.

To enter or correct one station by hand, or to load results of the CSRS-PPP service, use **Benchmarks** ([Section 12](#12-benchmarks)).

> [!TIP]
> **Example.** Choose `gravitas_example/station_coordinates_gnss.txt`. GRAVITAS finds 60 stations to update.

## 7. Enter the absolute gravity stations

The AG stations fix the gravity level of the network. Adjusting needs at least one; validating needs two.

Press **Absolute gravity** in the main window.

![Absolute gravity window with the five AG stations of the example.](user_guide_v2_images/07_absolute_gravity_window.png)

1. **Available Gravity Benchmarks**: select a station.
2. **Add as Absolute Benchmark**: the station goes to the upper list.
3. **Absolute Gravity [mGal]** and **Uncertainty [mGal]**: type both values.
4. **Save value**: accept them. Repeat steps 1 to 4 for each AG station.
5. **Save**: write the AG stations to the project.

> [!IMPORTANT]
> Both values are in **mGal**. An uncertainty of 2 microGal is 0.002 mGal.

> [!TIP]
> **Example.** Enter these five stations. The values are in `gravitas_example/absolute_gravity_stations.csv`.
>
> | AG station | Gravity (mGal) | Uncertainty (mGal) |
> |---|---|---|
> | nd01 | 980114.458 | 0.002 |
> | nd03 | 980095.777 | 0.002 |
> | nd05 | 980056.505 | 0.002 |
> | nd08 | 980007.416 | 0.002 |
> | nd10 | 980133.691 | 0.002 |

## 8. Adjust the network

GRAVITAS combines the gravity differences of all the lines with the AG values in a least-squares adjustment (Sobrero et al. 2024).

Press **Network adjustment** in the main window.

![Network adjustment window after the adjustment of the example.](user_guide_v2_images/08_network_adjustment_window.png)

1. **Adjust Network**: run the adjustment.
2. **Results**: check that the chi-square test passed. If it did not, follow the steps of [Appendix B](#b-messages-and-what-to-do).
3. **Map**: AG stations are triangles. Outliers are red or blue.
4. **Outlier information**: observations that the adjustment left out, with their residuals in mGal.
5. **Leave-one-out validation (LOOCV)...**: validate the AG stations ([Section 9](#9-validate-the-ag-stations-loocv)).
6. **Output Result**: save the solution ([Section 10](#10-save-the-solution)).

A second window shows the histograms of the residuals. **View Solution** shows the adjusted gravity in a table.

**Leave out a line or an AG station.** Double-click it in its list and press **Adjust Network** again. What is switched off is in blue. This does not change the project.

> [!TIP]
> **Example.** Press **Adjust Network**. You should obtain:
>
> - variance of unit weight 0.962;
> - chi-square test: passed (134 degrees of freedom, 1 iteration);
> - a priori uncertainty of the gravimeters (A): g101 0.015 mGal, g102 0.025 mGal, g103 0.032 mGal.

## 9. Validate the AG stations (LOOCV)

The leave-one-out cross-validation (LOOCV) checks each AG station against the rest of the network (Sobrero et al. 2024, 2025). GRAVITAS leaves one AG station out, adjusts the network again, and compares the adjusted gravity at that station with its AG value. It repeats this for each active AG station.

1. Press **Leave-one-out validation (LOOCV)...** in the adjustment window.
2. Choose where to save the table. The figure is saved next to it, with the same name.

![LOOCV of the example: residual of each AG station and its 95 % interval.](user_guide_v2_images/09_loocv_figure.png)

**How to read it.** A station passes when its interval includes zero: the residual (AG value minus adjusted gravity) is not larger than 2σ. If a station does not pass, check its AG value and the lines that tie it to the network.

> [!NOTE]
> A station marked *n/e* (not estimable) has no other active AG station in its part of the network. It is not a failure. With only two AG stations, the LOOCV is a single independent check.

> [!TIP]
> **Example.** The five stations pass:
>
> | AG station | Residual (mGal) | 2σ (mGal) |
> |---|---|---|
> | nd01 | +0.005 | 0.028 |
> | nd03 | −0.013 | 0.041 |
> | nd05 | +0.010 | 0.031 |
> | nd08 | −0.014 | 0.041 |
> | nd10 | −0.002 | 0.038 |

## 10. Save the solution

The solution is a text file with the gravity, uncertainty, free-air anomaly and Bouguer anomaly of each station.

Press **Output Result** in the adjustment window.

![Window to save the solution.](user_guide_v2_images/10_save_solution_window.png)

1. **...**: choose the name of the output file.
2. **Remove if uncertainty >= (mGal)**: leave out the stations with a large uncertainty.
3. **Remove benchmarks with no adjusted gravity** and **Remove benchmarks with no ellipsoidal height**: leave out incomplete stations.
4. **Save**: write the file. **Save KML** writes the stations for Google Earth.

> [!NOTE]
> The anomalies need the EGM2008 geoid grid. The first time, GRAVITAS offers to download it (828 MB, only once). If the download stops, the next one continues from the same point.

> [!TIP]
> **Example.** Save the solution as `example_solution.txt` with the default options. The file has 60 stations. Compare it with the expected one in [Section 13](#13-compare-two-solutions).

## 11. Line statistics

This window finds the lines with problems and shows their graphs.

Press **Line statistics** in the main window.

![Line statistics window of the example.](user_guide_v2_images/11_line_statistics_window.png)

1. **Gravity Lines**: select a line. Red lines have residuals larger than 3 standard deviations. Yellow lines have no closure: no station was repeated, so they have no residuals.
2. **Plot line**: open the graph of the line, with the option selected on its left.
3. **Instruments**: double-click a gravimeter to switch all its observations in this line off or on.
4. **Benchmarks**: double-click a station to switch off or on only its observations with the selected gravimeter.
5. **Save**: write the changes to the project. What is switched off is in blue.

**Find benchmark in line...** selects the first line that has a station. **Select line from Map...** selects the line that you click on the map. **Network Analysis Plot...** draws how the stations are connected to the AG stations.

**All the lines of a gravimeter.** **Instruments > Statistics...** draws a histogram of its residuals, and **Instruments > Drifts...** one of its drifts.

> [!TIP]
> **Example.** nd05-nd07 and nd07-nd08 are in red: they have residuals larger than the limit, 0.074 mGal. Select one and press **Plot line** to see it. Do not switch anything off, or your results will not match this guide.

## 12. Benchmarks

A benchmark is a station of the project. Use this window to correct its coordinates, or to add or delete one.

Press **Benchmarks** in the main window.

![Benchmarks window.](user_guide_v2_images/12_benchmarks_window.png)

1. **Search Benchmark**: type the first letters of the name.
2. **Benchmark Metadata**: type latitude, longitude and ellipsoidal height, or X, Y and Z. GRAVITAS computes the others.
3. **Load CSRS-PPP results...**: take the coordinates from files of the CSRS-PPP online service.
4. **Save and Exit**: write the changes to the project and to every line that uses the station.

An empty **Height [m]** means that the station has no ellipsoidal height. A height of 0 m is a valid height.

**New Benchmark...** adds a station. **Delete current Benchmark...** deletes the selected one at once, only if no line uses it.

### CSRS-PPP results

Choose the `.zip` files as the service sends them, or the `.sum` files. One file is used for the selected station. With several files, GRAVITAS finds the station of each one by its name. It shows how much each station moves and asks before it uses the coordinates.

> [!NOTE]
> Use the same reference frame for all the stations if you can. GRAVITAS tells you when the frames are different, or when the epochs are more than one year apart.

## 13. Compare two solutions

Use this window to see what changed between two solutions of a network. It does not need an open project.

Press **Compare two solutions** in the main window.

![Comparison of the expected solution of the example with your solution.](user_guide_v2_images/13_compare_solutions_window.png)

1. **Old solution:** press **Browse...** and choose the first file.
2. **New solution:** choose the second file.
3. **Compare**: pair the stations by name and compare them.
4. **Summary**: stations missing or added, differences of gravity (old minus new), and uncertainties.

**Large gravity change if |old - new| > (mGal):** sets the difference from which a station is listed. **Figures** draws histograms and maps. **Save table...** writes the differences of every station.

> [!TIP]
> **Example.** Compare `gravitas_example/expected_solution.txt` (old) with your `example_solution.txt` (new). All the 60 stations are in both files, and the mean, minimum and maximum differences are 0.000 mGal. **If you get this, you have completed the example.**

## A. File formats

### Excel line file

Use one sheet for each gravimeter and direction, named `<gravimeter>-F` (forward) or `<gravimeter>-R` (reverse), for example `g101-F`. Each row is one observation:

| Column | Content |
|---|---|
| 1 | Station name, 4 characters |
| 2 | Time in UTC, written as `yyyy-mm-dd HH:MM` |
| 3, 4 | Latitude and longitude, in decimal degrees |
| 5, 6, 7 | The three readings |
| 8 | Vertical offset, in m |

The first row can be a header. GRAVITAS skips it and tells you.

**Vertical offset.** It is the vertical distance from the station marker to the point of the gravity measurement. It is negative when the marker is above that point. For example:

- −2 m: the gravimeter is on the ground, next to a GNSS station 2 m high;
- +0.3 m: the marker is buried 0.3 m below the ground;
- 0 m: the coordinates are already reduced to the ground.

GRAVITAS keeps one offset for each station: the first one that it reads (Sobrero et al. 2024, Supplementary Information).

### Coordinates file

A text file with one station per line, no header, and the columns separated by spaces: name, a column that is not read, and geocentric X, Y and Z in m.

```text
sy05 2026 614765.6760 -4841473.3168 4093095.7842
```

### Solution file

A text file with one row for each station: number, name, latitude, longitude, ellipsoidal height, gravity, uncertainty, free-air anomaly, Bouguer anomaly and geoid undulation. Gravity values are in mGal; height and undulation are in m.

### Files for Google Earth and for the tablet

| Option of the menu **Lines** | What it writes |
|---|---|
| **Benchmarks > Output benchmarks with no height** | Google Earth file of the stations with no ellipsoidal height |
| **View/Export rejected benchmarks** | Google Earth file of the lines; it marks the stations measured with fewer than two active gravimeters |
| **Export database for tablet...** | Stations and calibration tables for the tablet (Log4G) |

### Files of the example

The command of [Section 1](#1-install-gravitas) makes the folder `gravitas_example` with these files:

| File or folder | What it is |
|---|---|
| `instruments` | Calibration tables of the three gravimeters |
| `lines_excel` | Eight lines in the Excel format |
| `lines_log4g` | Eight lines in the tablet format |
| `station_coordinates_gnss.txt` | GNSS coordinates of the stations |
| `absolute_gravity_stations.csv` | Values of the AG stations |
| `expected_solution.txt` | The solution that you should obtain |
| `true_gravity.csv` | The gravity values used to make the readings |
| `all_observations.csv` | All the readings in one table |

## B. Messages and what to do

This list explains the messages that need more detail.

### Main window

| Message | What happened | What to do |
|---|---|---|
| "GRAVITAS cannot read these files of the project" | Some files of the project are damaged. GRAVITAS has a copy of each file in the folder `backup`, from before the last time that you saved. | Press **Use the previous version**. GRAVITAS replaces the damaged files with the copies and opens the project. Your last change in those files is lost: open those lines, gravimeters or stations, and enter the change again. |
| "This project cannot be opened, because GRAVITAS cannot read these files" | Some files of the project are damaged, and GRAVITAS does not have a good copy of every damaged file. | If you made a copy of the project before, copy the files of the message from your copy to the same folder of the project (for example, the file of a line to the folder `lines`). Then open the project again. If you have no copy, see "Report a problem" in [Appendix C](#c-recovery-backups-and-shared-projects). |
| "Work that was not saved" | GRAVITAS or the computer stopped before you saved your last changes. GRAVITAS kept a copy of the changes. | Press **Recover**. A window opens with your changes. Check the values and press **Save line** or **Save** in that window. If you press **Discard**, the changes are lost. |
| "Project already open" | The same project is open in another GRAVITAS window on this computer. | Continue in the other window. If you want to use the new window, close the other window first and open the project again. |
| "Project open on another computer" | Another person has the project open, or GRAVITAS did not close correctly on the other computer. | Press **Cancel** and ask the other person to close GRAVITAS. Press **Open anyway** only if you are sure that nobody is using the project. If two people save at the same time, the changes of one person are lost. |
| "The map is drawn without relief" | GRAVITAS could not download the elevation data, usually because there is no internet connection. | You can continue: the stations and lines on the map are correct. To see the relief, connect to the internet and leave the window open. GRAVITAS tries again every minute. |

### Gravimeters

| Message | What happened | What to do |
|---|---|---|
| "Paste only the column of values in mGal of the calibration table" | The box **Calibration curve** is empty or contains text, for example the title of a column. | Delete the text, leave only the numbers in mGal, and press **Save**. |
| "The calibration was not saved: value ... is not larger than value ..." | Each value of the table must be larger than the value before. You probably pasted another column of the table, for example the factors. | Paste the column with the total value in mGal at the counter readings 0, 100, 200, and so on. Then press **Save**. |
| "Gravimeter ... was not removed, because these saved lines were measured with it" | The lines in the message need the calibration of this gravimeter, so GRAVITAS did not delete the gravimeter. | If you only want to correct the calibration, paste the new table and press **Save**. If you want to delete the gravimeter, first take the lines of the message out of the project ([Appendix C](#c-recovery-backups-and-shared-projects)). The readings of the other gravimeters in those lines also go out. |

### Gravity lines

| Message | What happened | What to do |
|---|---|---|
| "There is no calibration file for gravimeter ..." | The file has readings of a gravimeter that is not in the project. | If the name in the file is correct, add the gravimeter with the same name ([Section 4](#4-enter-the-gravimeters)). If the name is wrong, correct the name in the file (in an Excel file, the name of the sheet). Then load the file again. |
| "The calibration file of gravimeter ... has no calibration values" | The gravimeter is in the project, but its calibration table is empty. | Press **Gravimeters** in the main window, select the gravimeter, paste its calibration table and press **Save**. Then load the file again. |
| "Readings in the file you are loading that are outside the calibration table of their gravimeter" | A reading is larger than the last counter reading of the calibration table. The reading has a typing error, the sheet has the name of another gravimeter, or the table is incomplete. | Compare the readings of the message with your field notes, and check the name of the gravimeter in the file. If something is wrong, correct the file. If both are correct, paste the complete calibration table ([Section 4](#4-enter-the-gravimeters)). Then load the file again. |
| "The file you are loading was measured on a different date from the line already in this window" | The window already had a line, and the new file is from another day. GRAVITAS added the readings of the new file to that line, so the line now has readings of two days. | If the two files are from the same survey, you can press **Save line**. If they are from different surveys, do not save. Close the window and press **Don't save**. Then open the window again and load each file separately: load the file, press **Save line**, and press **New line**. |
| "... measurements of the file you are loading were not added" | The file has stations that are not in the line of the window. In a line, all the gravimeters must measure the same stations. GRAVITAS added only the readings of the other stations. | If the file belongs to another line, or a station name in the file is wrong, do not save. Close the window and press **Don't save**. Correct the names in the file, open the window again, and load the files of each line separately. If the names are correct, you can press **Save line**, but the line will not have the readings of the stations in the message. |
| "Offsets in the file you are loading differ from the offsets stored in the project" | The vertical offset of a station in the file is not the offset that the project already has. GRAVITAS used the offset of the project, not the offset of the file. | Check the offset of the station in your field notes. If the offset of the project is correct, press **Save line**. If the offset of the project is wrong, type the correct value in the column **Offset** of the table and press **Save line**. This corrects only the open line: do the same in the other lines with that station. |
| "Coordinates in the file you are loading differ from the coordinates stored in the project" | A station of the file has the same name as a station of the project, but is more than 100 m away. GRAVITAS used the coordinates of the project. | If both are the same station, you can press **Save line**. If they are different stations, close the window and press **Don't save**, change the name of the station in the file, and load the file again. |
| "Instrument without closure!" | The selected gravimeter did not measure the same stations again in this line, so GRAVITAS cannot calculate the drift. The network adjustment does not use the readings of this gravimeter in this line. | Check if a reading is missing or switched off in the column **Active?**. If the gravimeter really measured each station only once, you do not need to do anything. |

### Network adjustment and LOOCV

| Message | What happened | What to do |
|---|---|---|
| "The project changed" | You changed lines, stations or AG values after you opened the adjustment window. The window still has the old values. | Close the adjustment window, press **Network adjustment** in the main window, and press **Adjust Network** again. |
| "AG value(s) outside the range of surface gravity in mGal" | The gravity value of an AG station has the wrong units or a typing error. | Press **Absolute gravity** in the main window and correct the value. For example, type 979812.345 (mGal), not 9.79812345 (m/s²). |
| "The network has no redundancy" | The network has only the minimum number of measurements, so GRAVITAS cannot calculate the uncertainties. | Check in the adjustment window if there are lines switched off (in blue), and double-click those lines to include the measurements. If no line is switched off, the network needs more field measurements: lines that connect the stations by another path, another gravimeter, or another AG station. |
| "The a priori uncertainty of gravimeter ... cannot be estimated" | This gravimeter has too few repeated measurements to calculate its uncertainty. | Load more lines measured with this gravimeter, if you have more lines. If not, double-click the lines of the message to leave those lines out, and press **Adjust Network** again. |
| "... were left out because they are not tied to any active AG station" | No line connects these stations with an AG station, so GRAVITAS cannot calculate their gravity. The results of the other stations are correct. | Check if an AG station or a line is switched off (in blue), and double-click the name to use that station or line. If nothing is switched off, load the line that connects these stations with the network, or add an AG station ([Section 7](#7-enter-the-absolute-gravity-stations)). |
| "The adjustment did not pass the chi-square test" | The differences between the measurements are not consistent with their uncertainties. There can be a wrong reading, time, station name or AG value. | Find the wrong measurement with the list **Outlier information**: follow the steps below this table. Do not use the solution before you check the measurements. |
| "LOOCV needs at least two AG stations" | The validation leaves one AG station out and uses the others, so one AG station is not enough. | Check if an AG station is switched off (in blue), and double-click its name to use the station. If the project has only one AG station, add another ([Section 7](#7-enter-the-absolute-gravity-stations)), or do not use the LOOCV. |

### If the chi-square test does not pass

1. In the adjustment window, look at the list **Outlier information**. Write down the lines and gravimeters that appear more than once. If none is repeated, write down all the lines of the list.
2. In the main window, press **Gravity lines**, and open each of those lines with **Open line**. Compare the readings, times and station names with your field notes. Correct the errors and press **Save line**.
3. In the main window, press **Absolute gravity**. Compare the values of the AG stations with their reports.
4. Close the adjustment window, open the window again, and press **Adjust Network**.
5. If the test still does not pass, double-click one of the lines that you wrote down, to leave the line out, and press **Adjust Network** again. Repeat with each line. If the test passes without a line, that line probably has the error.

## C. Recovery, backups and shared projects

**Changes that were not saved.** A window with changes asks before it closes. GRAVITAS also copies them every 10 seconds. If the program or the computer stops, it offers to recover them the next time that you open the project.

**Damaged files.** The folder `backup` of the project has the previous version of each file. If a file is damaged, GRAVITAS names it and offers to use that version.

**Shared folders.** Only one GRAVITAS can open a project at a time, so two people do not write in it together.

**Contents of a project folder.**

| File or folder | What it has |
|---|---|
| `project.json` | Description, stations, coordinates and AG values |
| `lines` | One file for each gravity line |
| `instruments` | One calibration file for each gravimeter |
| `backup` | The previous version of each file |

**Copy projects and lines.** Close GRAVITAS before you copy or move the files of a project.

To copy a project, or to make a backup, copy the whole project folder. You can open the copy in GRAVITAS as any other project.

To take a line out of a project, move the file of the line out of the folder `lines`. The next time you open the project, the line will not be in the list. To recover the line, move the file back to the folder `lines`.

To use a line in another project, copy the file of the line to the folder `lines` of the other project. The other project must already have the stations and gravimeters of the line.

If a station is missing, GRAVITAS will show its name and will not run the network adjustment. In that case, do not copy the file of the line. Load the original field file of the line in the other project, and GRAVITAS will add the missing stations. If you corrected the line in the first project, make the same corrections again.

Do not copy the file `project.json` from one project to another. If you do this, the stations, coordinates and AG values of the second project will be lost, and the project will have those of the first one.

**Report a problem.** Write what you did and what happened in the [Issues page of GRAVITAS](https://github.com/demiangomez/GRAVITAS/issues) (you need a free GitHub account): press **New issue** and describe the problem. Add the last log file: choose **Tools > Open the folder of the session logs** and drag the newest file to the text of the issue.

The Issues page is public. The log file has the actions of the session and the errors. It can have names of stations and lines, but no gravity values, readings or coordinates. If those names are confidential, delete them from the file first.

## D. Projects of the MATLAB version

GRAVITAS imports a project of the MATLAB version into a new folder and does not change the original.

1. Close GRAVITAS and add the package that reads MATLAB files:

   ```text
   uv tool install --python 3.13 "gravitas-adjust[matlab]"
   ```

2. Open GRAVITAS, press **Set working folder** and select the folder of the MATLAB project.
3. Press **Import**. The new project is next to the original, with `_python` at the end of its name.

> [!NOTE]
> The MATLAB version has no way to say that a height is unknown, so a height of exactly 0 m is read as no height. If it is real, type it again in **Benchmarks** ([Section 12](#12-benchmarks)).

## E. Maps, geoid grid and LOOCV from Python

**Maps.** The relief is SRTM15+ or, when it is not available, ETOPO1 (Amante and Eakins 2009), both from NOAA. GRAVITAS downloads it the first time that it draws a region and keeps a copy. To avoid the download, set the environment variable `GRAVITAS_NO_DOWNLOAD` to 1.

**Geoid grid.** It is the 1 x 1 arc-minute EGM2008 grid of NGA. It uses 933 MB of disk. If you already have the file `Und_min1x1_egm2008_isw=82_WGS84_TideFree_SE`, press **Choose the file...** when GRAVITAS asks for it.

**LOOCV with changes in some runs.** To find which line disturbs an AG station, you can switch off lines or observations only in the run that leaves that station out. This is done from Python. Write the changes in a file `changes.csv`:

```text
station,line,instrument,benchmark
nd03,nd02-nd03-2026-03-03,,
nd05,nd04-nd05-2026-03-05,g102,sy11
nd05,nd04-nd05-2026-03-05,*,sy12
```

The first row switches off a whole line when nd03 is left out. The second switches off one station of one gravimeter when nd05 is left out, and the third the same for all the gravimeters. Then open Python with `uv run --with gravitas-adjust python` and type:

```python
from gravitas_adjust.core.loocv import loocv, read_fold_changes
from gravitas_adjust.gui.adjust import write_loocv
from gravitas_adjust.io.project import Project

project = Project.open("example_project")
changes = read_fold_changes("changes.csv")
results = loocv(project.lines, project.stations, project.ag_stations, fold_changes=changes)
write_loocv("loocv_results.csv", results)
```

## References

Amante C, Eakins BW (2009) ETOPO1 1 Arc-Minute Global Relief Model: Procedures, Data Sources and Analysis. NOAA Technical Memorandum NESDIS NGDC-24. Data set: NOAA National Geophysical Data Center (2009) ETOPO1 1 Arc-Minute Global Relief Model. <https://doi.org/10.7289/V5C8276M>

Sobrero FS, Ahlgren K, Bevis MG, Gómez DD, Heck J, Echalar A, Caccamise DJ, Kendrick E, Montenegro P, Batistti A, Contreras Choque L, Catari JC, Tinta Sallico R, Guerra Trigo H (2024) A robust approach to terrestrial relative gravity measurements and adjustment of gravity networks. Journal of Geodesy 98:86. <https://doi.org/10.1007/s00190-024-01891-w>

Sobrero FS, Bevis MG, Gómez DD, Echalar A, Montenegro P, Kendrick E, Batistti A, Choque L, Catari J, Yucra Saavedra E, Manrique López D, Franco Prieto C (2025) Building a large-scale surface gravity network in Colombia using highly redundant measurements. Journal of Geodetic Science 15(1):20250187. <https://doi.org/10.1515/jogs-2025-0187>
