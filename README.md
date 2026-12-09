# Evaluation-tensile-test-hollow-specimens
This programm evaluates the data for a tensile test experiment on hollow specimens. The data provided follows from experiments on P500 steel for argon and hydrogen filled probes. The aim of this code was to evaluate the effect of hydrogen embrittlement.
The data provided was created created during an internship at Federal Institute for Materials Research and Testing/Bundesamt für Materialforschung (BAM) in Berlin and should not be used for a publication without their permission. The data consists of 9 tensile measurements of holow-specimens out of P500 steel. The specimen is 4 times filled with argon at 150 bar, 4 times filled with hydrogen at 150 bar and once filled with argon at 1 bar. The programm is suited to handle this data but can be easily adjusted for different data sets.

The provided code uses data for strain, stress, force, time and pressure in the specimen. The data ist ploted in three different graphs, Stress-Strain, Pressure-Time and Strain-Time. The programm detects when the probe fractures by checking specific conditions for pressure loss and sudden decrease in strain, the data after the breakpoint is marked red. Furthermore, a linear funcion is fitted on the elastic part of the Stress-Strain curve.* The slope of the linear function is printed as the Young's modulus. The fracture strain and the fracture stress are also printed out, these are just the last values of stress and strain before the detected fracture.



*For the fitting of the linear funtion linear regression is used. The uncertainty for the stress is determined to be 0.12% of the stress value the strain is considered as if it has no uncertainty.
