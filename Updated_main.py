import cProfile
import io
import pstats
import os
import json
import time
import numpy as np
import pandas as pd
from datetime import datetime
from multiprocessing import Pool, cpu_count, Manager, Lock
import galois

import Acr_Bal_Program
import Decimation_V02
import Excel_file_creation
import Flipped_check
import Generate_sequence
import filter_input_data
import filter_input_data_V02
import unique_sequence

# ✅ Define parameters
m = 13  # Field order
num_pieces = 1  # Number of pieces to divide the range into
start_index = 1  # Start index of combinations to process (1-based)
end_index = 1  # End index of combinations to process (1-based)
num_cores = cpu_count()  # Number of CPU cores to use

# ✅ Create a folder named with the value of m
folder_name = str(m)
os.makedirs(folder_name, exist_ok=True)

# ✅ Get MATLAB-compatible primitive polynomial
primitive_poly = galois.matlab_primitive_poly(2, m)
GF = galois.GF(2 ** m, irreducible_poly=primitive_poly, repr="power")

if 25 <= m <= 63:
    gf_compiled = GF.compile("jit-calculate")
elif m < 25:
    gf_compiled = GF.compile("jit-lookup")
    gf_table = {int(alpha): i for i, alpha in enumerate(GF.elements)}
else:
    gf_compiled = GF.compile("python-calculate")


# ✅ Function to compute autocorrelation using sequence differences
def compute_difference(sequence):
    N = len(sequence)
    results = []
    for k in range(N):
        shifted_sequence = np.roll(sequence, k)
        agreements = np.sum(sequence == shifted_sequence)
        disagreements = N - agreements
        result = agreements - disagreements
        results.append(result)
    return results


# ✅ Compute balance of a sequence
def calculate_balance(sequence):
    d = np.sum(sequence)
    return len(sequence) - 2 * d


# ✅ Function to get power representation safely
def get_power_representation(value):
    if value == 0:
        return None
    field_element = GF(value)
    try:
        return int(field_element.log())
    except AttributeError:
        return None


# ✅ Function to safely get the multiplicative order of alpha^power
def get_element_order_by_power(power):
    if power == 0 or power is None:
        return None
    try:
        element = GF.primitive_element ** power
        return int(element.multiplicative_order())
    except Exception:
        return None


# ✅ Function to create pieces based on number of pieces
def create_pieces(num_pieces):
    total_elements = 2 ** m - 1
    elements_per_piece = total_elements // num_pieces
    pieces = []
    for i in range(num_pieces):
        start = i * elements_per_piece + 1
        end = (i + 1) * elements_per_piece if i != num_pieces - 1 else total_elements
        pieces.append((start, end))
    with open(f"{folder_name}/pieces.txt", "w") as f:
        for i, (start, end) in enumerate(pieces, 1):
            f.write(f"Piece {i}: From {start} to {end}\n")
    return pieces


# ✅ Function to generate all combinations and save to file
def generate_all_combinations(num_pieces):
    combinations = []
    with open("all_piece_combinations.txt", "w") as f:
        for x0_piece in range(1, num_pieces + 1):
            for mu_piece in range(1, num_pieces + 1):
                combinations.append((x0_piece, mu_piece))
                f.write(f"x0_piece={x0_piece}, mu_piece={mu_piece}\n")
    return combinations


# ✅ Function to load selected combinations from range
def load_selected_combinations_from_range(start_idx, end_idx, file_path="all_piece_combinations.txt"):
    combos = []
    with open(file_path, "r") as f:
        all_lines = f.readlines()
        selected_lines = all_lines[start_idx - 1:end_idx]
        for line in selected_lines:
            if "x0_piece=" in line and "mu_piece=" in line:
                parts = line.strip().split(",")
                x0 = int(parts[0].split("=")[1])
                mu = int(parts[1].split("=")[1])
                combos.append((x0, mu))
    print(f"🔢 Loaded combos #{start_idx} to #{end_idx} ({len(combos)} total)")
    return combos


# ✅ Function to process a single combination
def process_combination(params):
    power_x0, power_mu = params

    alpha = GF.primitive_element
    Xn = alpha ** power_x0
    R = alpha ** power_mu
    one_ele = alpha ** (2 ** m - 1)

    sequence = []
    unique_powers = set()

    while True:
        int_value = int(Xn)
        if m < 25:
            power_repr = gf_table.get(int_value, -1)
        else:
            power_repr = get_power_representation(int_value) or -1

        if power_repr in unique_powers:
            break

        sequence.append(int_value)
        unique_powers.add(power_repr)
        Xn = Xn * R * (Xn + one_ele)

    binary_sequence = [int(x) % 2 for x in sequence]

    balance = calculate_balance(binary_sequence)
    unique_vals = compute_difference(binary_sequence)
    unique_vals = [abs(val) for val in unique_vals]
    acr_max = max(set(unique_vals[1:])) if len(unique_vals) > 1 else 0

    result = {
        "power_x0": int(power_x0),
        "power_mu": int(power_mu),
        "period": int(len(binary_sequence)),
        "acr_max": int(acr_max),
        "balance": int(balance)
    }

    return binary_sequence, result


def main(input_file_path, input_file_name, input_acr_value, input_balance_value):
    input_file = input_file_path

    # Step 1: Filter Data
    result = filter_input_data_V02.filter_data(input_file, input_acr_value, input_balance_value)

    # Step 2: Prepare Parameters for Parallel Processing
    params_list = [[int(item[0]), int(item[1])] for item in result]

    # Step 3: Parallelize process_combination
    with Pool(cpu_count()) as pool:
        results = pool.map(process_combination, params_list)

    # Step 4: Build all_sequence as before
    all_sequence = []
    for (binary_sequence, resultVal), item in zip(results, result):
        sequence = ''.join(str(ele) for ele in binary_sequence)
        all_sequence.append([sequence, [int(item[0]), int(item[1])]])

    # Step 5: Unique sequence analysis and decimation
    unique_sequence_before_decimation = Flipped_check.find_unique_sequences_v5(all_sequence)

    decimation_of_unique_sequence = []
    seq_no = 0
    for element in unique_sequence_before_decimation:
        ele = element[0]
        seq_no += 1
        decimated_values = Decimation_V02.generate_decimated_sequences(ele)
        dec_no = 0
        for val in decimated_values:
            dec_no += 1
            decimation_of_unique_sequence.append([val, element[1], seq_no, dec_no])

    unique_sequence_after_decimation = Flipped_check.find_unique_sequences_v5(decimation_of_unique_sequence)

    # Step 6: Write results to files
    OG_file_name = input_file_name.removesuffix('.txt')

    # Defaults for Excel entry tracking if no items pass matching filters
    first_x0 = "N/A"
    first_mu = "N/A"
    first_x0_order = "N/A"
    first_mu_order = "N/A"

    # Unique before decimation
    file_name = f"{OG_file_name}_unique_{input_acr_value}_{input_balance_value}_new.txt"
    output_folder_before_dec = f"m{m}_UniqueBeforeDecimation_new"
    os.makedirs(output_folder_before_dec, exist_ok=True)
    path_unique_before_dec = os.path.join(output_folder_before_dec, file_name)

    with open(path_unique_before_dec, 'w') as of:
        U_C = 0
        for value in unique_sequence_before_decimation:
            original_seq = value[0]
            seq = [int(d) for d in str(original_seq)]
            acr = Acr_Bal_Program.compute_acr(seq)
            balance = Acr_Bal_Program.calculate_balance(seq)

            p_x0 = value[1][0]
            p_mu = value[1][1]
            # 🆕 Lookup orders for both x0 and mu
            x0_order = get_element_order_by_power(p_x0)
            mu_order = get_element_order_by_power(p_mu)

            if acr <= input_acr_value and balance <= abs(input_balance_value):
                if U_C == 0:
                    first_x0 = p_x0
                    first_mu = p_mu
                    first_x0_order = x0_order
                    first_mu_order = mu_order
                U_C += 1
                # 🆕 Added mu_order to the text log format
                of.write(
                    f"power_x0 : {p_x0},power_mu : {p_mu},x0_order : {x0_order},mu_order : {mu_order},period : {len(original_seq)},acr_val : {acr},balance : {balance},sequence : {original_seq}\n")

    # Decimation sequences of unique sequence
    file_name = f"{OG_file_name}_decimated_{input_acr_value}_{input_balance_value}_new.txt"
    output_folder_decimation = f"m{m}_DecimatedSequence_new"
    os.makedirs(output_folder_decimation, exist_ok=True)
    path_decimation = os.path.join(output_folder_decimation, file_name)

    with open(path_decimation, 'w') as of:
        for value in decimation_of_unique_sequence:
            original_seq = value[0]
            seq = [int(d) for d in str(original_seq)]
            acr = Acr_Bal_Program.compute_acr(seq)
            balance = Acr_Bal_Program.calculate_balance(seq)

            p_x0 = value[1][0]
            p_mu = value[1][1]
            x0_order = get_element_order_by_power(p_x0)
            mu_order = get_element_order_by_power(p_mu)

            if acr <= input_acr_value and balance <= abs(input_balance_value):
                of.write(
                    f"sequence no : S{value[2]},power_x0 : {p_x0},power_mu : {p_mu},x0_order : {x0_order},mu_order : {mu_order},period : {len(original_seq)},acr_val : {acr},balance : {balance},sequence : {original_seq}, decimation no : d{value[3]}\n")

    # Unique after decimation
    file_name = f"{OG_file_name}_decimated_unique_{input_acr_value}_{input_balance_value}_new.txt"
    output_folder_after_dec = f"m{m}_UniqueAfterDecimation_new"
    os.makedirs(output_folder_after_dec, exist_ok=True)
    path_unique_after_dec = os.path.join(output_folder_after_dec, file_name)

    with open(path_unique_after_dec, 'w') as output_file:
        D_U_C = 0
        for value in unique_sequence_after_decimation:
            original_seq = value[0]
            seq = [int(d) for d in str(original_seq)]
            acr = Acr_Bal_Program.compute_acr(seq)
            balance = Acr_Bal_Program.calculate_balance(seq)

            p_x0 = value[1][0]
            p_mu = value[1][1]
            x0_order = get_element_order_by_power(p_x0)
            mu_order = get_element_order_by_power(p_mu)

            if acr <= input_acr_value and balance <= abs(input_balance_value):
                D_U_C += 1
                output_file.write(
                    f"sequence no : S{value[2]},power_x0 : {p_x0},power_mu : {p_mu},x0_order : {x0_order},mu_order : {mu_order},period : {len(original_seq)},acr_val : {acr},balance : {balance},sequence : {original_seq}, decimation no : d{value[3]}\n")

    # 🆕 Append the matching parameters including BOTH order structures to your tracking array row
    excel_row.append(
        [m, period, first_x0, first_x0_order, first_mu, first_mu_order, input_acr_value, input_balance_value, U_C,
         D_U_C])

if __name__ == "__main__":

    folder_name = "13_op"
    excel_row = []

    with open('13.txt', 'r') as in_file:
        for line in in_file:
            parts = line.strip().split(',')
            period = parts[0]
            acr = int(parts[1])
            balance = int(parts[2])
            for filename in os.listdir(folder_name):
                if filename.endswith(f"_{period}.txt"):
                    file_path = os.path.join(folder_name, filename)
                    main(file_path, filename, acr, balance)

    # Writing tracking matrix payload down to spreadsheet engine
    Excel_file_creation.write_to_excel(excel_row, m)