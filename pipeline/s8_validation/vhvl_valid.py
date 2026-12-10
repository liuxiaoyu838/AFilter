import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import joblib
import pandas as pd
import numpy as np
import os

# Open the log file with buffering=1 for line-by-line writing
model_log = open('vhvl_RF_models.csv', 'w+', buffering=1)
model_path = ROOT + '/18_training/RandomForest/vhvl'
count_list = os.listdir(model_path)

# Write the header for the CSV log
model_log.write('model_path,false_count,all_false,true_count,all_true\n')

for ccount in count_list:
    models_dir = os.path.join(model_path, ccount, 'models')
    
    # Ensure the models directory exists to avoid errors
    if not os.path.isdir(models_dir):
        continue  # Skip this ccount if models directory doesn't exist
    
    model_list = os.listdir(models_dir)
    
    for ii in model_list:

        try:

            model_file_path = os.path.join(models_dir, ii)

            # Load the model package which includes 'model', 'features', and 'optimal_threshold'
            model_package = joblib.load(model_file_path)
            model = model_package['model']
            selected_features = model_package['features']

            # Retrieve the optimal threshold; handle cases where it might be missing
            optimal_threshold = model_package.get('optimal_threshold', 0.5)

            # Load the input data
            input_data = pd.read_csv('New_vhvl_valid_set.csv')
            X_input = input_data[selected_features].values
            y_true = input_data.iloc[:, -1].values

            # Get predicted probabilities from the model
            try:
                y_proba = model.predict_proba(X_input)[:, 1]  # Probability of the positive class
            except AttributeError:
                # If the model doesn't have predict_proba, use decision function or predict
                try:
                    y_proba = model.decision_function(X_input)
                    # Normalize decision function output if necessary
                    if y_proba.min() != -1 or y_proba.max() != 1:
                        y_proba = (y_proba - y_proba.min()) / (y_proba.max() - y_proba.min())
                except AttributeError:
                    # Fallback to predict and treat as probabilities
                    y_pred = model.predict(X_input)
                    y_proba = y_pred.astype(float)

            # Apply the optimal threshold to get binary predictions
            y_pred = (y_proba >= optimal_threshold).astype(int)

            # Alternatively, if you prefer to use predict directly with a custom threshold:
            # y_pred = model.predict(X_input) >= optimal_threshold
            # However, this depends on how your model was trained. Using predict_proba is recommended if available.

            # Initialize counters
            false_count = 0  # True Negatives
            true_count = 0   # True Positives
            all_false = 0    # All actual negatives
            all_true = 0     # All actual positives

            for i in range(len(y_true)):
                if y_true[i] == 0:
                    all_false += 1
                    if y_pred[i] == 0:
                        false_count += 1  # Correctly predicted negative
                if y_true[i] == 1:
                    all_true += 1
                    if y_pred[i] == 1:
                        true_count += 1  # Correctly predicted positive

            # Write the results to the log file
            model_log.write(f"{model_file_path},{false_count},{all_false},{true_count},{all_true}\n")

        except:
            continue

# Close the log file after processing all models
model_log.close()

