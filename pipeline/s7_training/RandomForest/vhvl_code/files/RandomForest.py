from sklearn.ensemble import RandomForestClassifier
import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split, StratifiedKFold
from sklearn.metrics import roc_curve, auc
import matplotlib.pyplot as plt
import joblib
import os
import random

# Create directories for models, ROC curves, and data analysis
os.makedirs('pr', exist_ok=True)
os.makedirs('models', exist_ok=True)
os.makedirs('roc_curves', exist_ok=True)
os.makedirs('data_analysis', exist_ok=True)
all_data_analysis = open('data_analysis.csv', 'w+', buffering=1)

for iiii in [random.randint(0, 100000000) for _ in range(500)]:
    # Load data
    data = pd.read_csv('New_vhvl_train_set.csv')

    data_analysis = open(f'data_analysis/{iiii}_data_analysis.csv', 'w+', buffering=1)

    # Extract features and labels
    X = data.iloc[:, 1:-1].values
    y = data.iloc[:, -1].values

    # Split into training and testing sets
    X_train_full, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.2, random_state=iiii
    )

    train_data = pd.DataFrame(X_train_full, columns=data.columns[1:-1])

    # Train initial model to get feature importances
    model = RandomForestClassifier(n_estimators=100, max_depth=5, random_state=iiii, class_weight={1: 1})
    model.fit(X_train_full, y_train)

    importances = model.feature_importances_
    feature_names = data.columns[1:-1].tolist()
    feature_ranking = sorted(zip(feature_names, importances), key=lambda x: x[1], reverse=True)

    top10_features = feature_ranking[:10]
    selected_features = [name for name, _ in top10_features]

    X_train_subset = train_data[selected_features].values
    X_test_subset = pd.DataFrame(X_test, columns=data.columns[1:-1])[selected_features].values

    # Cross-validation
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=iiii)
    fold_aucs = []
    fold_optimal_thresholds = []
    fold_tpr = []
    fold_fpr = []

    fold_tpr_for_plot = []
    fold_fpr_for_plot = []

    for fold, (train_idx, val_idx) in enumerate(skf.split(X_train_subset, y_train)):
        X_train_fold = X_train_subset[train_idx]
        y_train_fold = y_train[train_idx]
        X_val_fold = X_train_subset[val_idx]
        y_val_fold = y_train[val_idx]

        # Train model for this fold
        model_fold = RandomForestClassifier(n_estimators=100, max_depth=5, random_state=iiii, class_weight={1: 1})
        model_fold.fit(X_train_fold, y_train_fold)

        # Predict probabilities
        y_scores_fold = model_fold.predict_proba(X_val_fold)[:, 1]

        # # Save model and features
        # joblib.dump({
        #     'model': model_fold,
        #     'features': selected_features
        # }, f'models/random_forest_model_iteration_{iiii}_fold_{fold}.pkl')

        # Compute ROC curve
        fpr_fold, tpr_fold, thresholds_fold = roc_curve(y_val_fold, y_scores_fold)
        auc_fold = auc(fpr_fold, tpr_fold)
        fold_aucs.append(auc_fold)

        # Find optimal threshold where TPR >= 90% and FPR is minimized
        eligible_indices = np.where(tpr_fold >= 0.9)[0]
        if len(eligible_indices) > 0:
            min_fpr = np.min(fpr_fold[eligible_indices])
            optimal_idx_fold = eligible_indices[np.argmin(fpr_fold[eligible_indices])]
        else:
            # Fallback to highest TPR if no TPR >= 90%
            optimal_idx_fold = np.argmax(tpr_fold)
        optimal_threshold_fold = thresholds_fold[optimal_idx_fold]

        # Save model and features along with the optimal threshold
        joblib.dump({
            'model': model_fold,
            'features': selected_features,
            'optimal_threshold': optimal_threshold_fold  # Add this line
        }, f'models/random_forest_model_iteration_{iiii}_fold_{fold}.pkl')

        fold_optimal_thresholds.append(optimal_threshold_fold)
        fold_tpr.append(tpr_fold[optimal_idx_fold])
        fold_fpr.append(fpr_fold[optimal_idx_fold])

        fold_tpr_for_plot.append(tpr_fold)
        fold_fpr_for_plot.append(fpr_fold)

        # Log fold details
        data_analysis.write(
            f"    Fold {fold + 1} AUC: {auc_fold:.2%}, Threshold: {optimal_threshold_fold:.2f}, TPR: {tpr_fold[optimal_idx_fold]:.2%}, FPR: {fpr_fold[optimal_idx_fold]:.2%}" + '\n')

    # Calculate average metrics
    average_auc = np.mean(fold_aucs)
    average_threshold = np.mean(fold_optimal_thresholds)
    average_tpr = np.mean(fold_tpr)
    average_fpr = np.mean(fold_fpr)

    joblib.dump({
        'tpr': fold_tpr_for_plot,
        'fpr': fold_fpr_for_plot
    }, f'pr/random_forest_pr_iteration_{iiii}.pkl')

    # Log iteration results
    data_analysis.write(f"Iteration {iiii}: Cross-validated AUC = {average_auc:.2%}" + '\n')
    data_analysis.write(f"  Average Optimal Threshold: {average_threshold:.2f}" + '\n')
    data_analysis.write(f"  Average TPR at optimal threshold: {average_tpr:.2%}" + '\n')
    data_analysis.write(f"  Average FPR at optimal threshold: {average_fpr:.2%}" + '\n')
    all_data_analysis.write(f"{iiii},{average_auc},{average_threshold},{average_tpr},{average_fpr}\n")

    # Plot ROC curves
    plt.figure()
    colors = ['r', 'g', 'b', 'c', 'm']
    for fold in range(5):
        plt.plot(fold_fpr_for_plot[fold], fold_tpr_for_plot[fold], color=colors[fold],
                 label=f'Fold {fold + 1} (AUC={fold_aucs[fold]:.2f})')
    plt.plot([0, 1], [0, 1], 'k--')
    plt.xlabel('False Positive Rate')
    plt.ylabel('True Positive Rate')
    plt.title(f'ROC Curves (Iteration {iiii})')
    plt.legend(loc='lower right')
    plt.grid(True)
    plt.savefig(f'roc_curves/roc_iteration_{iiii}.png')
    plt.close()

    # Log top features
    data_analysis.write("  Top10特征及其重要性：" + '\n')
    for feature, importance in top10_features:
        data_analysis.write(f"    {feature}: {importance:.4f}" + '\n')

    data_analysis.close()

all_data_analysis.close()
