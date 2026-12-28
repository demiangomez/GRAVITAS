# Changes

Versions have the form N.N.N: the first number changes when projects or results are no longer compatible, the second when
there are new functions, and the third when there are only corrections.

## 2.0.0 (not published yet)

First version in Python. It replaces the MATLAB version (1.1.0), which is no longer maintained.

- GRAVITAS is installed with one command on macOS, Windows and Linux. MATLAB is not needed.
- The network adjustment gives the same gravity values as the MATLAB program from which it was translated: the largest
  difference in three networks is less than 1e-6 mGal.
- Projects of the MATLAB version are imported into a new folder. The original project does not change.
- Leave-one-out cross-validation (LOOCV) of the network adjustment, with the absolute gravity stations.
- A new calibration of a gravimeter can update the gravity lines of the project that were measured with it.
- GRAVITAS keeps the previous version of each file of a project, and a copy of the changes that were not saved.
- New user guide, with an example network to learn the program.
- Not included: the import of old g2Gravity projects and of a folder of GPS solutions.
