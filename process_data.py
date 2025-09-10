import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

def process_ensemble(filename, num_runs, time_axis):
    """
    Loads a multi-sheet Excel file, interpolates each run onto a common time axis,
    and calculates the mean and standard deviation of the ensemble.
    """
    print(f"Processing '{filename}'...")
    all_runs_interp = []
    
    # Load all 150 runs from the Excel file
    xls = pd.ExcelFile(filename)
    for i in range(num_runs):
        sheet_name = f"Run_{i + 1}"
        df = pd.read_excel(xls, sheet_name=sheet_name)
        
        # Interpolate the data from this run onto the common time_axis
        # This handles the irregular time steps from the SSA
        df_interp = pd.DataFrame(columns=df.columns)
        for col in df.columns:
            if col != 'time':
                df_interp[col] = np.interp(time_axis, df['time'], df[col])
        df_interp['time'] = time_axis
        all_runs_interp.append(df_interp)

    # Concatenate all interpolated DataFrames into a single structure
    # This aligns them by the time_axis for easy averaging
    concat_df = pd.concat(all_runs_interp)
    
    # Calculate mean and std dev at each time point
    mean_df = concat_df.groupby('time').mean().reset_index()
    std_df = concat_df.groupby('time').std().reset_index()
    
    return mean_df, std_df

def calculate_absolute_error(model_df, truth_df, species):
    """
    Calculates the Absolute Error between a model and the ground truth at each time point.
    """
    return np.abs(model_df[species] - truth_df[species])

# --- 1. Configuration ---
# Use the longer MAX_TIME from the mid-trajectory failure experiment
NUM_RUNS = 150
MAX_TIME = 30.0 
TIME_POINTS = 1000 # Increased points for better resolution over the long time axis
sp = 'P' # Species of interest for error calculation

# Define the common time axis for interpolation
common_time_axis = np.linspace(0, MAX_TIME, TIME_POINTS)

# --- 2. Data Processing ---
# Process the ground truth data to get the mean and std dev
ground_truth_mean, ground_truth_std = process_ensemble(
    'GroundTruth.xlsx', NUM_RUNS, common_time_axis
)

# Process the pure sQSSA data (we only need the mean)
sqssa_mean, _ = process_ensemble(
    'Pure_sQSSA.xlsx', NUM_RUNS, common_time_axis
)

# Process the hybrid model data (we only need the mean)
hybrid_mean, _ = process_ensemble(
    'HybridModel.xlsx', NUM_RUNS, common_time_axis
)

# --- 3. Error Calculation ---
# Calculate Absolute Error for the species at each time point
sqssa_abs_error = calculate_absolute_error(sqssa_mean, ground_truth_mean, species=sp)
hybrid_abs_error = calculate_absolute_error(hybrid_mean, ground_truth_mean, species=sp)
# Extract the mean thermodynamic power from the pure sQSSA runs
thermo_power_sqssa = sqssa_mean['ThermodynamicPower']

# Create DataFrame with error data
error_data = pd.DataFrame({
    'Time': common_time_axis,
    'Pure_sQSSA_Error': sqssa_abs_error,
    'Hybrid_Model_Error': hybrid_abs_error,
    'Ground_Truth_StdDev': ground_truth_std[sp],
    'Thermodynamic_Power': thermo_power_sqssa
})

# Save to Excel file
output_filename = f'error_analysis_{sp}.xlsx'
error_data.to_excel(output_filename, index=False)
print(f"\nError data saved to '{output_filename}'")

# --- 4. Visualization 1: Error and Power Analysis ---
fig1, ax1 = plt.subplots(figsize=(14, 8))

# Plotting Numerical Error on the left Y-axis
color = 'tab:red'
ax1.set_xlabel('Time', fontsize=14)
ax1.set_ylabel('Numerical Error (Absolute Error of Product)', color=color, fontsize=14)
ax1.plot(common_time_axis, sqssa_abs_error, color=color, linestyle='-', label='Pure sQSSA Error')
ax1.plot(common_time_axis, hybrid_abs_error, color='tab:blue', linestyle='--', label='Hybrid Model Error')
ax1.plot(common_time_axis, ground_truth_std[sp], color='tab:orange', linestyle=':', label='Ground Truth Std Dev')
ax1.tick_params(axis='y', labelcolor=color)
ax1.grid(True, which='both', linestyle=':', linewidth=0.5)
ax1.set_ylim(bottom=0) # Error cannot be negative

# Creating a second Y-axis for the Thermodynamic Power
ax2 = ax1.twinx()
color = 'tab:green'
ax2.set_ylabel('Thermodynamic Power (A⋅J)', color=color, fontsize=14)
ax2.plot(common_time_axis, thermo_power_sqssa, color=color, linestyle=':', label='sQSSA Thermodynamic Power')
ax2.tick_params(axis='y', labelcolor=color)
ax2.axhline(0, color='black', linewidth=1.5, linestyle='--') # The zero-power line

# Final Touches for Figure 1
fig1.suptitle('Hypothesis Validation: Thermodynamic vs. Numerical Error', fontsize=16, fontweight='bold')
fig1.legend(loc='upper right', bbox_to_anchor=(0.9, 0.9))
fig1.tight_layout(rect=[0, 0, 1, 0.96])
plt.savefig(f'error_analysis_plot_{sp}.png')

print(f"Analysis complete. Error plot saved to 'error_analysis_plot_{sp}.png'")


# --- 5. Visualization 2: Concentration Trajectories ---
fig2, ax_traj = plt.subplots(figsize=(14, 8))

# Plot the mean of the ground truth SSA as a solid line
ax_traj.plot(common_time_axis, ground_truth_mean[sp], color='black', linestyle='-', label='Ground Truth (SSA Mean)')

# Add a shaded region for the standard deviation of the ground truth
ax_traj.fill_between(
    common_time_axis,
    ground_truth_mean[sp] - ground_truth_std[sp],
    ground_truth_mean[sp] + ground_truth_std[sp],
    color='orange',
    alpha=0.3,
    label='Ground Truth (Std Dev)'
)

# Plot the pure sQSSA trajectory
ax_traj.plot(common_time_axis, sqssa_mean[sp], color='red', linestyle='-', label='Pure sQSSA')

# Plot the hybrid model trajectory
ax_traj.plot(common_time_axis, hybrid_mean[sp], color='blue', linestyle='--', label='Hybrid Model')

# Final Touches for Figure 2
ax_traj.set_xlabel('Time', fontsize=14)
ax_traj.set_ylabel(f'Product Concentration [{sp}]', fontsize=14)
ax_traj.grid(True, which='both', linestyle=':', linewidth=0.5)
ax_traj.legend(loc='lower right', fontsize=12)
fig2.suptitle('Comparison of Model Trajectories for Product Concentration', fontsize=16, fontweight='bold')
fig2.tight_layout(rect=[0, 0, 1, 0.96])
plt.savefig(f'concentration_trajectories_plot_{sp}.png')

print(f"Trajectory plot saved to 'concentration_trajectories_plot_{sp}.png'")
