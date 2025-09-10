# run_hybrid.py
#
# This script runs simulations using either the pure stochastic Quasi-Steady-State
# Approximation (stQSSA) or the self-correcting hybrid model. The hybrid model
# starts with stQSSA and switches to a full SSA if a thermodynamic inconsistency
# is detected.

import numpy as np
import math
import pandas as pd
import openpyxl

# --- 1. Functions ---

def calculate_thermodynamics(S_t, P_t, E_0, kinetic_params, T=310.15):
    """
    Reconstructs the full state from an stQSSA state and calculates thermodynamic properties.
    
    Args:
        S_t (float): Current substrate count.
        P_t (float): Current product count.
        E_0 (float): Total enzyme count.
        kinetic_params (dict): Dictionary of kinetic rate constants.
        T (float): Temperature in Kelvin.
        
    Returns:
        tuple: (Net Affinity, reconstructed_state_dict)
    """
    R = 8.314  # Ideal gas constant
    k1, k_1, k2, k_2 = kinetic_params['k1'], kinetic_params['k_1'], kinetic_params['k2'], kinetic_params['k_2']
    
    # Reconstruct the full state based on the stQSSA algebraic assumption
    km = (k_1 + k2) / k1
    ES_t = max(0, E_0 * S_t / (km + S_t))
    E_t = max(0, E_0 - ES_t)
    reconstructed_state = {'E': E_t, 'S': S_t, 'ES': ES_t, 'P': P_t}

    # Standard Gibbs free energy of formation for each species
    g_S, g_E = 0, 0
    g_ES = math.log(k_1 / k1) if k1 > 0 else 0
    g_P = math.log((k_1 * k_2) / (k1 * k2)) if k1 > 0 and k2 > 0 else g_ES - 10
    gibbs_numbers = {'S': g_S, 'E': g_E, 'ES': g_ES, 'P': g_P}

    # Calculate chemical potential for each species
    mus = {}
    for species, count in reconstructed_state.items():
        concentration = count if count > 1e-9 else 1e-9 # Avoid log(0)
        mus[species] = R * T * (gibbs_numbers[species] + math.log(concentration))

    # Net affinity for the overall S -> P reaction
    A_net = mus['S'] - mus['P']
    return A_net, reconstructed_state

def run_simulation(params, max_time, enable_switching, thermo_threshold, s_threshold):
    """
    Runs either a pure stQSSA or a hybrid simulation.
    
    Args:
        params (dict): Simulation parameters.
        max_time (float): Maximum simulation time.
        enable_switching (bool): If True, runs the hybrid model. If False, pure stQSSA.
        thermo_threshold (float): Power threshold to trigger the switch.
        s_threshold (int): Substrate count at which to stop the simulation.
        
    Returns:
        pd.DataFrame: A DataFrame containing the time-series data.
    """
    time = 0.0
    # State is [E, S, ES, P], but only S and P are explicitly tracked in stQSSA mode
    state = np.array([params['E0'], params['S0'], 0, 0])
    results = [{'E': state[0], 'S': state[1], 'ES': state[2], 'P': state[3], 'time': time, 'ThermodynamicPower': 0.0}]
    
    stoichiometry = np.array([
        [-1,  1,  1, -1], [-1,  1,  0,  0], [ 1, -1, -1,  1], [ 0,  0,  1, -1]
    ])

    mode = 'sQSSA'
    
    while time < max_time and state[1] > s_threshold:
        power = 0.0
        
        if mode == 'sQSSA':
            # --- stQSSA Mode ---
            S = state[1]
            Vmax = params['k2'] * params['E0']
            km = (params['k_1'] + params['k2']) / params['k1']
            propensity = (Vmax * S) / (km + S) if (km + S) > 0 else 0
            a0 = propensity
            
            if a0 <= 1e-9: break
            
            # Time step for the single effective reaction S -> P
            tau = (1.0 / a0) * math.log(1.0 / np.random.rand())
            
            state[1] -= 1  # Substrate consumed
            state[3] += 1  # Product created
            flux = propensity

            # --- THERMODYNAMIC GUARDRAIL CHECK ---
            A_net, _ = calculate_thermodynamics(
                S_t=state[1], P_t=state[3], E_0=params['E0'], kinetic_params=params
            )
            power = A_net * flux

            # --- SWITCHING LOGIC ---
            if power < thermo_threshold and enable_switching:
                print(f"    -> VIOLATION at t={time:.4f}. Power={power:.2f}. Switching to Full SSA.")
                mode = 'full_model'
                # Reconstruct full state to initialize the full SSA
                _, full_state = calculate_thermodynamics(
                    S_t=state[1], P_t=state[3], E_0=params['E0'], kinetic_params=params
                )
                state = np.array([full_state['E'], full_state['S'], full_state['ES'], full_state['P']])
        
        else: # mode == 'full_model'
            # --- Full SSA Mode (Gillespie Algorithm) ---
            E, S, ES, P = state
            propensities = np.array([
                params['k1'] * E * S, params['k_1'] * ES,
                params['k2'] * ES, params['k_2'] * E * P
            ])
            a0 = np.sum(propensities)
            if a0 <= 1e-9: break
            
            tau = (1.0 / a0) * math.log(1.0 / np.random.rand())
            reaction_index = np.searchsorted(np.cumsum(propensities), np.random.rand() * a0)
            state += stoichiometry[:, reaction_index]

        time += tau
        results.append({'E': state[0], 'S': state[1], 'ES': state[2], 'P': state[3], 'time': time, 'ThermodynamicPower': power})

    return pd.DataFrame(results)

# --- 2. Main Execution Logic ---
if __name__ == '__main__':

    # --- CONFIGURATION ---
    SQSSA_UNFRIENDLY_PARAMS = {
        'k1': 0.1, 'k_1': 0.1, 'k2': 1.0, 'k_2': 0.01,
        'E0': 20, 'S0': 400
    }
    
    NUM_RUNS = 150
    MAX_TIME = 50.0
    
    # Set to False to run pure stQSSA, True to run the hybrid model
    ENABLE_SWITCHING = True

    if ENABLE_SWITCHING:
        output_filename = 'HybridModel.xlsx'
        print("--- CONFIGURATION: Hybrid Model (Switcher Enabled) ---")
    else:
        output_filename = 'Pure_sQSSA.xlsx'
        print("--- CONFIGURATION: Pure sQSSA Model (Switcher Disabled) ---")
        
    print(f"Parameters: {SQSSA_UNFRIENDLY_PARAMS}")
    
    with pd.ExcelWriter(output_filename, engine='openpyxl') as writer:
        for i in range(NUM_RUNS):
            print(f"Running simulation {i + 1}/{NUM_RUNS}...")
            results_df = run_simulation(
                params=SQSSA_UNFRIENDLY_PARAMS, 
                max_time=MAX_TIME, 
                enable_switching=ENABLE_SWITCHING,
                thermo_threshold=0.0,
                s_threshold=1
            )
            results_df.to_excel(writer, sheet_name=f"Run_{i + 1}", index=False)
    
    print(f"\nSuccessfully completed {NUM_RUNS} runs.")
    print(f"Data saved to '{output_filename}'")
