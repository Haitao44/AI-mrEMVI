# ==============================================================================
# Script Name: 04_Extract_Segmentation_Metrics.py
# Description: Extracts voxel-level segmentation metrics (e.g., Dice) from 
#              nnU-Net's summary.json and calculates the 95% Confidence Intervals
#              to report statistical uncertainty.
# ==============================================================================

import json
import numpy as np
import scipy.stats as st

# 1. Define the path to your nnU-Net summary.json
# (Adjust the path to match your repository structure)
json_file_path = './data/summary.json'

def calculate_95_ci(data):
    """Calculate the mean and 95% confidence interval for a list of numbers."""
    n = len(data)
    mean_val = np.mean(data)
    se = st.sem(data)
    # Use t-distribution for 95% CI
    ci_lower, ci_upper = st.t.interval(0.95, n-1, loc=mean_val, scale=se)
    return mean_val, ci_lower, ci_upper

def main():
    # Load the nnU-Net generated JSON file
    with open(json_file_path, 'r') as f:
        summary_data = json.load(f)
    
    # Check if 'metric_per_case' exists in the JSON (standard nnU-Net output format)
    if 'metric_per_case' not in summary_data:
        print("Error: 'metric_per_case' not found in the provided JSON.")
        return

    metrics_per_case = summary_data['metric_per_case']
    
    # Initialize lists to store Dice scores for each label
    # Label 1: Tumor, Label 2: Intravascular tumor signal, Label 3: Dilated vessel
    dice_label_1 = []
    dice_label_2 = []
    dice_label_3 = []

    # Extract Dice scores across all patients
    for case in metrics_per_case:
        metrics = case.get('metrics', {})
        if '1' in metrics:
            dice_label_1.append(metrics['1'].get('Dice', 0))
        if '2' in metrics:
            dice_label_2.append(metrics['2'].get('Dice', 0))
        if '3' in metrics:
            dice_label_3.append(metrics['3'].get('Dice', 0))

    # Calculate and print Mean and 95% CI for each class
    print("=== Segmentation Performance (Dice) with 95% CI ===")
    
    for label_name, dice_list in zip(['Label 1 (Tumor)', 'Label 2 (Intravascular Tumor)', 'Label 3 (Dilated Vessel)'], 
                                     [dice_label_1, dice_label_2, dice_label_3]):
        if dice_list:
            mean_val, ci_lower, ci_upper = calculate_95_ci(dice_list)
            print(f"{label_name}:")
            print(f"  Mean Dice: {mean_val:.4f}")
            print(f"  95% CI:   [{ci_lower:.4f}, {ci_upper:.4f}]\n")

if __name__ == "__main__":
    main()