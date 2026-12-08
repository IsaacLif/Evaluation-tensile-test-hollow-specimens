
import numpy as np
import matplotlib.pyplot as plt
import os

def linear(x_values, y_values, y_errors): # Weighted linear regression y = a*x + b; returns a, b and their estimated standard deviations da and db
    x = np.array(x_values, dtype='float64')
    y = np.array(y_values, dtype='float64')
    dy = np.array(y_errors, dtype='float64')

    # Minimization of the sum of squared deviations (chi-squared) (solution of a system of equations)
    S = 1/(np.sum(1/dy**2)*np.sum(x**2/dy**2) - np.sum(x/dy**2)**2) # Auxiliary variable
    b = S * (np.sum(x**2/dy**2)*np.sum(y/dy**2)-np.sum(x/dy**2)*np.sum((x*y)/dy**2))
    a = S * (np.sum(1/dy**2)*np.sum((x*y)/dy**2)-np.sum(x/dy**2)*np.sum(y/dy**2))

    db = np.sqrt(S * np.sum(x**2/dy**2))
    da = np.sqrt(S * np.sum(1/dy**2))

    chi_2 = np.sum(((y-a*x-b)/dy)**2)
    chi_2_red = chi_2 / (len(x)-2)                 # Reduced chi-squared # -2 because there are two parameters

    print_results = False
    if print_results:
        print("Linear regression y = a*x + b")
        print(f"a = {a:.6g} ± {da:.6g}")
        print(f"b = {b:.6g} ± {db:.6g}")
        print(f"chi^2     = {chi_2:.4f}")
        print(f"chi^2_red = {chi_2_red:.4f}")

    return a, b, da, db


file_paths = [os.path.join(os.getcwd(), "Data tensile-test", "AR1_1.txt"), # used data paths
              os.path.join(os.getcwd(), "Data tensile-test", "AR150_1.txt"),
              os.path.join(os.getcwd(), "Data tensile-test", "AR150_2.txt"),
              os.path.join(os.getcwd(), "Data tensile-test", "AR150_3.txt"),
              os.path.join(os.getcwd(), "Data tensile-test", "AR150_4.txt"),
              os.path.join(os.getcwd(), "Data tensile-test", "H150_1.txt"),
              os.path.join(os.getcwd(), "Data tensile-test", "H150_2.txt"),
              os.path.join(os.getcwd(), "Data tensile-test", "H150_3.txt"),
              os.path.join(os.getcwd(), "Data tensile-test", "H150_4.txt")
              ]

names_1 = [ # Names for legend
    "AR1_1",
    "AR150_1",
    "AR150_2",
    "AR150_3",
    "AR150_4",
    "H150_1",
    "H150_2",
    "H150_3",
    "H150_4"
]

colors_1 = [   # Color for measurement curves
    "darkred",
    "darkgreen",
    "darkgreen",
    "darkgreen",
    "darkgreen",
    "darkblue",
    "darkblue",
    "darkblue",
    "darkblue"
]

colors_2 = [   # Color for regression lines
    "red",
    "green",
    "green",
    "green",
    "green",
    "blue",
    "blue",
    "blue",
    "blue"
]

line_styles = [ # Line styles
    "-",
    "-",
    "--",
    "-.",
    ":",
    "-",
    "--",
    "-.",
    ":"
]


def read_data(file_path):
    file = open(file_path, "r")                       # Reads table copied from Excel
    lines = file.readlines()  # Split content into lines
    file.close()  # Close file
    strain = []     # Empty list for strain values
    stress_MPa = []  # Empty list for stress values
    stress_errors_MPa = []  # Empty list for stress uncertainties
    force_N = []  # Empty list for force values
    time_s = []
    pressure_bar = []
    for line in lines:  # Iterate over all lines
        ls = line.split()   # Split line into individual values
        strain.append(float(ls[3])*0.01)  # Strain in %
        stress_MPa.append(float(ls[2]))  # Stress in MPa
        force_N.append(float(ls[1]))  # Force in N
        time_s.append(float(ls[0]))   # Time in s
        pressure_bar.append(float(ls[5])) # Pressure in bar
        stress_errors_MPa.append(float(ls[2])*0.0012)  # Stress uncertainty in MPa (relative uncertainty of 0.12% according to the calibration manual)
    return strain, stress_MPa, stress_errors_MPa, force_N, time_s, pressure_bar

def stopping_condition(strain, stress_MPa, stress_errors_MPa, force_N, time_s, pressure_bar): # Removes the last fifth of a second of measurements, as well as measurements after a pressure change of more than 0.05 bar between two measurements (if pressure is still present)
    r = time_s[-1]-0.2
    d = pressure_bar[0]-20
    discarded_strain = []
    discarded_stress_MPa = []
    discarded_time_s = []
    discarded_pressure_bar = []
    while time_s[-1]>r or pressure_bar[-1]<d or abs(pressure_bar[-2]-pressure_bar[-1])>0.05: # Conditions for removal of values
        discarded_strain.append(strain[-1])   # All removed values are stored in separate lists
        discarded_stress_MPa.append(stress_MPa[-1])
        discarded_time_s.append(time_s[-1])
        discarded_pressure_bar.append(pressure_bar[-1])

        strain.pop(-1) # Removes values
        stress_MPa.pop(-1)
        stress_errors_MPa.pop(-1)
        force_N.pop(-1)
        time_s.pop(-1)
        pressure_bar.pop(-1)
    return strain, stress_MPa, stress_errors_MPa, force_N, time_s, discarded_strain, discarded_stress_MPa, discarded_time_s, discarded_pressure_bar

def select_data(strain, stress_MPa, stress_errors_MPa, force_N): # Selects data for linear regression (Force: 5000-10000 Newton)
    i = 0
    selected_strain = []
    selected_stress_MPa = []
    selected_stress_errors_MPa = []
    while force_N[i]<5000:
        i = i+1
    while force_N[i]<10000:
        selected_strain.append(strain[i])
        selected_stress_MPa.append(stress_MPa[i])
        selected_stress_errors_MPa.append(stress_errors_MPa[i])
        i = i + 1
    return selected_strain, selected_stress_MPa, selected_stress_errors_MPa


# Calculate values for figures
i = 0
for file_path in file_paths:
    strain, stress_MPa, stress_errors_MPa, force_N, time_s, pressure_bar = read_data(file_path)
    strain, stress_MPa, stress_errors_MPa, force_N, time_s, discarded_strain, discarded_stress_MPa, discarded_time_s, discarded_pressure_bar = stopping_condition(strain, stress_MPa, stress_errors_MPa, force_N, time_s, pressure_bar)
    selected_strain, selected_stress_MPa, selected_stress_errors_MPa = select_data(strain, stress_MPa, stress_errors_MPa, force_N) # Selects only values from the linear region (between 5000 and 10000 N)
    print(names_1[i] + ": ")
    a, b, da, db = linear(selected_strain, selected_stress_MPa, selected_stress_errors_MPa)  # Linear regression
    print(f"Young's modulus in GPa {(a/1000):.5g}")
    print(f"Fracture stress in MPa:{(stress_MPa[-1]):.5g}")
    print(f"Fracture strain in %: {(strain[-1]*100):.5g}")
    fit_x_values = np.linspace(selected_strain[0], selected_strain[-1], 1000)  # List of x-values for the plot
    #plt.errorbar(strain, stress_MPa, yerr=stress_errors_MPa, fmt="o", color=colors_1[i], capsize=6, capthick=2,label=names_1[i])  # Measurement points with error bars
    #plt.plot(strain, stress_MPa,marker='o', markersize=12, linewidth=2, linestyle='dashed') # Connect data points with straight lines

    plt.figure("Stress-Strain")
    plt.plot(strain, stress_MPa, linewidth=1,label=names_1[i], color=colors_1[i], linestyle=line_styles[i]) # Connect data points with straight lines #Measurement data (Stress-Strain)
    plt.plot(discarded_strain, discarded_stress_MPa, linewidth=1, color="red", linestyle=line_styles[i]) # Connect data points with straight lines #Discarded data (Stress-Strain)

    plt.plot(fit_x_values, b + a * fit_x_values, color=colors_2[i], linestyle=line_styles[i], linewidth=2)  # Regression line
    # plt.plot(fit_x_values, b + db + (a - da) * fit_x_values, color=colors_1[i])  # Upper boundary line
    # plt.plot(fit_x_values, b - db + (a + da) * fit_x_values, color=colors_1[i])  # Lower boundary line

    plt.figure("Strain-Time")
    plt.plot(time_s, strain, linewidth=1,label=names_1[i], color=colors_1[i], linestyle=line_styles[i]) # Connect data points with straight lines #Measurement data (Time-Strain)
    plt.plot(discarded_time_s, discarded_strain, linewidth=1, color="red", linestyle=line_styles[i]) # Connect data points with straight lines #Discarded data (Time-Strain)

    plt.figure("Pressure-Time")
    plt.plot(time_s, pressure_bar, linewidth=1,label=names_1[i], color=colors_1[i], linestyle=line_styles[i]) # Connect data points with straight lines #Measurement data (Time-Pressure)
    plt.plot(discarded_time_s, discarded_pressure_bar, linewidth=1, color="red", linestyle=line_styles[i]) # Connect data points with straight lines #Discarded data (Time-Pressure)

    i += 1


# Plot figures
plt.figure("Strain-Time")
plt.title("Strain-Time Diagram")
plt.xlabel("Time in s")
plt.ylabel("Strain")
plt.legend(loc="best")

plt.figure("Pressure-Time")
plt.title("Pressure-Time Diagram")
plt.xlabel("Time in s")
plt.ylabel("Pressure in bar")
plt.legend(loc="best")

plt.figure("Stress-Strain")
plt.title("Stress-Strain Diagram")
plt.xlabel("Strain")
plt.ylabel("Stress in MPa")
plt.legend(loc="best")

plt.show()
