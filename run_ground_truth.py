# run_ground_truth.py
#
# This script runs the full Gillespie Stochastic Simulation Algorithm (SSA)
# for the elementary Michaelis-Menten reaction network. This serves as the
# "ground truth" for the model comparisons.

import numpy as np
import math
import pandas as pd
import openpyxl

# --- 1. Functions ---

def calculate_thermodynamics(state_dict, kinetic_params, T=310.15):
    """
    Calculates the chemical affinities for the elementary reactions.
    
    Args:
        state_dict (dict): A dictionary of current species counts {'E', 'S', 'ES', 'P'}.
        kinetic_params (dict): A dictionary of kinetic rate constants.
        T (float): Temperature in Kelvin.
        
    Returns:
        dict: A dictionary containing the affinities for the binding and catalysis steps.
    """
    R = 8.314  # Ideal gas constant
    k1, k_1, k2, k_2 = kinetic_params['k1'], kinetic_params['k_1'], kinetic_params['k2'], kinetic_params['k_2']

    # Standard Gibbs free energy of formation for each species, derived from rate constants
    g_S, g_E = 0, 0
    g_ES = math.log(k_1 / k1) if k1 > 0 else 0
    g_P = math.log((k_1 * k_2) / (k1 * k2)) if k1 > 0 and k2 > 0 else g_ES - 10
    gibbs_numbers = {'S': g_S, 'E': g_E, 'ES': g_ES, 'P': g_P}

    # Calculate chemical potential for each species
    mus = {}
    for species, count in state_dict.items():
        concentration = count if count > 1e-9 else 1e-9  # Avoid log(0)
        mus[species] = R * T * (gibbs_numbers[species] + math.log(concentration))

    # Calculate affinities for the two elementary reactions
    A_bind = mus['E'] + mus['S'] - mus['ES']
    A_catalyze = mus['ES'] - (mus['E'] + mus['P'])
    
    return {'bind': A_bind, 'catalyze': A_catalyze}

def run_full_ssa(params, max_time, s_threshold):
    """
    Implements the Gillespie SSA for the full Michaelis-Menten model.
    
    Args:
        params (dict): Dictionary with initial conditions (E0, S0) and kinetic rates.
        max_time (float): The maximum simulation time.
        s_threshold (int): The simulation stops if substrate count falls below this.
        
    Returns:
        pd.DataFrame: A DataFrame containing the time-series data for the simulation run.
    """
    time = 0.0
    state = np.array([params['E0'], params['S0'], 0, 0])  # [E, S, ES, P]
    
    results = [{'E': state[0], 'S': state[1], 'ES': state[2], 'P': state[3], 'time': time, 'ThermodynamicPower': 0.0}]
    
    # Stoichiometry matrix for [E, S, ES, P] species
    # Columns correspond to reactions: E+S->ES, ES->E+S, ES->E+P, E+P->ES
    stoichiometry = np.array([
        [-1,  1,  1, -1],
        [-1,  1,  0,  0],
        [ 1, -1, -1,  1],
        [ 0,  0,  1, -1]
    ])

    while time < max_time and state[1] > s_threshold:
        E, S, ES, P = state
        
        # Calculate propensities for the four elementary reactions
        propensities = np.array([
            params['k1'] * E * S,
            params['k_1'] * ES,
            params['k2'] * ES,
            params['k_2'] * E * P
        ])
        
        a0 = np.sum(propensities)
        if a0 <= 1e-9: break

        # Determine time until next reaction and which reaction occurs
        tau = (1.0 / a0) * math.log(1.0 / np.random.rand())
        reaction_index = np.searchsorted(np.cumsum(propensities), np.random.rand() * a0)

        # Calculate thermodynamic power for logging purposes
        affinities = calculate_thermodynamics(dict(zip(['E','S','ES','P'], state)), params)
        power = 0.0
        if reaction_index == 0: power = affinities['bind'] * (propensities[0] - propensities[1])
        if reaction_index == 1: power = affinities['bind'] * (propensities[0] - propensities[1])
        if reaction_index == 2: power = affinities['catalyze'] * (propensities[2] - propensities[3])
        if reaction_index == 3: power = affinities['catalyze'] * (propensities[2] - propensities[3])

        # Update state and time
        state += stoichiometry[:, reaction_index]
        time += tau
        
        results.append({'E': state[0], 'S': state[1], 'ES': state[2], 'P': state[3], 'time': time, 'ThermodynamicPower': power})

    return pd.DataFrame(results)

# --- 2. Main Execution Logic ---
if __name__ == '__main__':
    
    # --- CONFIGURATION ---
    # Parameters for the mid-trajectory failure experiment
    SQSSA_UNFRIENDLY_PARAMS = {
        'k1': 0.1, 'k_1': 0.1, 'k2': 1.0, 'k_2': 0.01,
        'E0': 20, 'S0': 400
    }
    
    NUM_RUNS = 150
    MAX_TIME = 50.0
    S_THRESHOLD = 1
    OUTPUT_FILENAME = 'GroundTruth.xlsx'
    
    print(f"--- Running Ground Truth (Full SSA) Simulations ---")
    print(f"Parameters: {SQSSA_UNFRIENDLY_PARAMS}")
    
    # Run the ensemble of simulations and save to a multi-sheet Excel file
    with pd.ExcelWriter(OUTPUT_FILENAME, engine='openpyxl') as writer:
        for i in range(NUM_RUNS):
            print(f"Running simulation {i + 1}/{NUM_RUNS}...")
            results_df = run_full_ssa(
                params=SQSSA_UNFRIENDLY_PARAMS, 
                max_time=MAX_TIME, 
                s_threshold=S_THRESHOLD
            )
            results_df.to_excel(writer, sheet_name=f"Run_{i + 1}", index=False)
    
    print(f"\nSuccessfully completed {NUM_RUNS} runs.")
    print(f"Ground truth data saved to '{OUTPUT_FILENAME}'")
