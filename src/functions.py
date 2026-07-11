import os
import re
import warnings
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

FIGURES_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(FIGURES_DIR, exist_ok=True)


def _slugify(text):
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")


def _save_fig(filename):
    """Saves the current matplotlib figure to figures/ at dpi=150."""
    plt.savefig(os.path.join(FIGURES_DIR, filename), dpi=150, bbox_inches="tight")


def fit_l1_logreg(X, y, C, seed=42, solver="liblinear", max_iter=1000):
    """
    Fits an L1-penalized LogisticRegression, silencing this sklearn version's
    'penalty is deprecated in favor of l1_ratio' Future/UserWarning for penalty="l1".
    """
    from sklearn.linear_model import LogisticRegression

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=FutureWarning)
        warnings.simplefilter("ignore", category=UserWarning)
        model = LogisticRegression(
            penalty="l1", C=C, solver=solver,
            max_iter=max_iter, random_state=seed
        )
        model.fit(X, y)
    return model


# ── Data Loading ──────────────────────────────────────────────────────────────

def load_data(filepath: str) -> pd.DataFrame:
    return pd.read_csv(filepath)


def overview_data(df: pd.DataFrame, target_col: str) -> None:
    print(f"Dataset Shape: {df.shape}")
    print(f"\nClass distribution for '{target_col}':")
    print(df[target_col].value_counts(dropna=False))
    print(f"\nPercentage Distribution of Classes:")
    print(df[target_col].value_counts(normalize=True, dropna=False) * 100)


# ── Split ─────────────────────────────────────────────────────────────────────

def split_data(df, target_col, group_col, meta_cols, test_size=0.2, random_state=42):
    """
    Stratified group split: all cells of a patient stay in the same split.
    Uses StratifiedGroupKFold to maintain class balance without patient leakage.
    """
    feature_cols = [c for c in df.columns if c not in meta_cols and c != target_col]
    X      = df[feature_cols]
    y      = df[target_col]
    groups = df[group_col]

    n_splits = round(1 / test_size)
    sgkf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=random_state)
    train_idx, test_idx = next(sgkf.split(X, y, groups))

    X_train    = X.iloc[train_idx].reset_index(drop=True)
    X_test     = X.iloc[test_idx].reset_index(drop=True)
    y_train    = y.iloc[train_idx].reset_index(drop=True)
    y_test     = y.iloc[test_idx].reset_index(drop=True)
    meta_train = df.iloc[train_idx][meta_cols].reset_index(drop=True)
    meta_test  = df.iloc[test_idx][meta_cols].reset_index(drop=True)

    return X_train, X_test, y_train, y_test, meta_train, meta_test


def report_split(y_train, y_test, meta_train, meta_test, group_col="Patient_ID"):
    """
    Prints split sizes, class balance, and patient assignment — verifies no leakage.
    """
    total = len(y_train) + len(y_test)
    print(f"Train : {len(y_train):>5} cells ({len(y_train)/total*100:.1f}%)")
    print(f"Test  : {len(y_test):>5} cells ({len(y_test)/total*100:.1f}%)")

    print("\n── Class balance ──")
    for name, y in [("Train", y_train), ("Test", y_test)]:
        vc = y.value_counts(normalize=True) * 100
        print(f"  {name}: Quiescent (0) = {vc.get(0, 0):.1f}%  |  Activated (1) = {vc.get(1, 0):.1f}%")

    print("\n── Patients per split ──")
    train_patients = set(meta_train[group_col].unique())
    test_patients  = set(meta_test[group_col].unique())
    print(f"  Train ({len(train_patients)}): {sorted(train_patients)}")
    print(f"  Test  ({len(test_patients)}):  {sorted(test_patients)}")

    overlap = train_patients & test_patients
    if overlap:
        print(f"\n  WARNING: patient-level leakage detected — {overlap}")
    else:
        print("\n  No patient overlap — split is clean")


# ── EDA (train set only) ──────────────────────────────────────────────────────

def eda_class_distribution(y_train):
    """Bar + pie chart of class counts in the training set."""
    counts = y_train.value_counts().sort_index()
    pcts   = y_train.value_counts(normalize=True).sort_index() * 100
    labels = ["Quiescent (0)", "Activated (1)"]
    colors = ["#4C72B0", "#DD8452"]

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    axes[0].bar(labels, counts.values, color=colors)
    axes[0].set_title("Class Counts")
    axes[0].set_ylabel("Number of cells")
    for i, v in enumerate(counts.values):
        axes[0].text(i, v + 40, str(v), ha="center", fontweight="bold")

    axes[1].pie(pcts.values, labels=labels, autopct="%1.1f%%",
                colors=colors, startangle=90)
    axes[1].set_title("Class Distribution")

    plt.suptitle("Class Distribution — Training Set", fontsize=13, fontweight="bold")
    plt.tight_layout()
    _save_fig("eda_class_distribution.png")
    plt.show()

    ratio = counts.max() / counts.min()
    print(f"Imbalance ratio (majority / minority): {ratio:.1f} : 1")


def eda_missing_values(X_train):
    """Checks for missing values in the training feature matrix."""
    n_missing = X_train.isnull().sum().sum()
    print(f"Missing values in train features: {n_missing}")
    if n_missing == 0:
        print("  No missing values detected")
    else:
        missing_per_gene = X_train.isnull().sum()
        print(missing_per_gene[missing_per_gene > 0])


def eda_sparsity(X_train, y_train):
    """
    Reports global and per-class sparsity (% zeros) and plots gene expression frequency.
    Sparsity is a defining characteristic of scRNA-seq data.
    """
    total_zeros     = (X_train == 0).sum().sum()
    global_sparsity = total_zeros / X_train.size * 100

    print(f"Global sparsity (train): {global_sparsity:.1f}% zeros")
    for cls in sorted(y_train.unique()):
        mask = (y_train == cls).values
        sp   = (X_train[mask] == 0).sum().sum() / X_train[mask].size * 100
        label = "Quiescent (0)" if cls == 0 else "Activated (1)"
        print(f"  {label}: {sp:.1f}% zeros")

    genes_expressed = (X_train > 0).sum(axis=0)
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.hist(genes_expressed, bins=50, color="#4C72B0", edgecolor="white")
    ax.set_xlabel("Number of cells expressing gene (> 0)")
    ax.set_ylabel("Number of genes")
    ax.set_title("Gene Expression Frequency — Training Set")
    plt.tight_layout()
    _save_fig("eda_gene_expression_frequency.png")
    plt.show()


def eda_tissue_distribution(meta_train, y_train):
    """Cross-tabulation and bar chart of Tissue × Class in the training set."""
    df_tmp = meta_train.copy()
    df_tmp["Target"] = y_train.values

    ct = pd.crosstab(df_tmp["Tissue"], df_tmp["Target"],
                     margins=True, margins_name="Total")
    ct.columns = [("Quiescent (0)" if c == 0 else ("Activated (1)" if c == 1 else c))
                  for c in ct.columns]
    print("Tissue × Class (Train):")
    print(ct)

    fig, ax = plt.subplots(figsize=(6, 4))
    df_tmp.groupby(["Tissue", "Target"]).size().unstack().plot(
        kind="bar", ax=ax, color=["#4C72B0", "#DD8452"]
    )
    ax.set_title("Tissue Distribution by Class — Training Set")
    ax.set_ylabel("Number of cells")
    ax.set_xlabel("")
    ax.legend(["Quiescent (0)", "Activated (1)"])
    plt.xticks(rotation=0)
    plt.tight_layout()
    _save_fig("eda_tissue_distribution.png")
    plt.show()


def eda_top_features(X_train, y_train, top_n=20):
    """
    Ranks genes by absolute mean-expression difference between classes.
    Returns a list of the top_n gene names.
    """
    mask0 = (y_train == 0).values
    mask1 = (y_train == 1).values

    mean0 = X_train[mask0].mean()
    mean1 = X_train[mask1].mean()
    diff  = (mean1 - mean0).abs().sort_values(ascending=False)

    top_genes = diff.head(top_n)
    fig, ax = plt.subplots(figsize=(11, 5))
    top_genes.plot(kind="bar", ax=ax, color="#55A868")
    ax.set_title(f"Top {top_n} Discriminating Genes (|mean class1 − mean class0|) — Train")
    ax.set_ylabel("Absolute mean difference")
    ax.set_xlabel("Gene")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    _save_fig("eda_top_discriminating_genes.png")
    plt.show()

    return top_genes.index.tolist()


def eda_pca(X_train, y_train, n_scree=50, random_state=42):
    """
    PCA visualization on the training set (scaled internally for visualization only).
    Plots PC1 vs PC2 colored by class + cumulative explained variance scree plot.
    """
    from sklearn.decomposition import PCA

    scaler_pca = StandardScaler()
    X_scaled = scaler_pca.fit_transform(X_train)

    n_components = min(n_scree, X_train.shape[0], X_train.shape[1])
    pca = PCA(n_components=n_components, random_state=random_state)
    X_pca = pca.fit_transform(X_scaled)

    colors = {0: "#4C72B0", 1: "#DD8452"}
    labels = {0: "Quiescent (0)", 1: "Activated (1)"}

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    for cls in sorted(y_train.unique()):
        mask = (y_train == cls).values
        axes[0].scatter(
            X_pca[mask, 0], X_pca[mask, 1],
            c=colors[cls], label=labels[cls],
            alpha=0.4, s=5, rasterized=True
        )
    axes[0].set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}% variance)")
    axes[0].set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}% variance)")
    axes[0].set_title("PC1 vs PC2 — Class Separability")
    axes[0].legend(markerscale=3)

    cumvar = np.cumsum(pca.explained_variance_ratio_) * 100
    axes[1].plot(range(1, len(cumvar) + 1), cumvar,
                 marker="o", markersize=3, color="#4C72B0", linewidth=1.5)
    axes[1].axhline(80, color="gray", linestyle="--", linewidth=1, label="80% threshold")
    axes[1].set_xlabel("Number of Principal Components")
    axes[1].set_ylabel("Cumulative Explained Variance (%)")
    axes[1].set_title("Scree Plot")
    axes[1].legend()

    plt.suptitle("PCA — Training Set", fontsize=13, fontweight="bold")
    plt.tight_layout()
    _save_fig("eda_pca.png")
    plt.show()

    idx = np.where(cumvar >= 80)[0]
    n_80 = f"{int(idx[0]) + 1}" if len(idx) > 0 else f">{n_components}"
    print(f"PC1: {pca.explained_variance_ratio_[0]*100:.1f}% | "
          f"PC2: {pca.explained_variance_ratio_[1]*100:.1f}%")
    print(f"Components needed to explain 80% of variance: {n_80}")


# ── Preprocessing ─────────────────────────────────────────────────────────────

def preprocess_features(X_train, X_test):
    """
    Fits StandardScaler on X_train only, then transforms both sets.
    Fitting on test data would cause leakage of test distribution into training.
    """
    scaler = StandardScaler()
    X_train_scaled = pd.DataFrame(
        scaler.fit_transform(X_train),
        columns=X_train.columns
    )
    X_test_scaled = pd.DataFrame(
        scaler.transform(X_test),
        columns=X_test.columns
    )
    return X_train_scaled, X_test_scaled, scaler


def report_preprocessing(X_train_raw, X_train_scaled):
    """Compares feature mean distributions before and after StandardScaler."""
    means_before = X_train_raw.mean()
    means_after  = X_train_scaled.mean()

    fig, axes = plt.subplots(1, 2, figsize=(12, 4))

    axes[0].hist(means_before, bins=50, color="#4C72B0", edgecolor="white")
    axes[0].set_title("Feature Means — Before Scaling")
    axes[0].set_xlabel("Mean expression")
    axes[0].set_ylabel("Number of genes")

    axes[1].hist(means_after, bins=50, color="#55A868", edgecolor="white")
    axes[1].set_title("Feature Means — After Scaling")
    axes[1].set_xlabel("Standardized mean (≈ 0)")
    axes[1].set_ylabel("Number of genes")

    plt.suptitle("Scaling Verification — Training Set", fontsize=13, fontweight="bold")
    plt.tight_layout()
    _save_fig("preprocessing_scaling_verification.png")
    plt.show()

    print(f"Before: mean of feature means = {means_before.mean():.4f} | "
          f"mean of feature stds = {X_train_raw.std().mean():.4f}")
    print(f"After : mean of feature means = {means_after.mean():.2e}  | "
          f"mean of feature stds = {X_train_scaled.std().mean():.4f}")


# ── LOPO Cross-Validation ─────────────────────────────────────────────────────

def run_lopo_cv(df, target_col, group_col, meta_cols, seed=42, exclude=None):
    """
    Leave-One-Patient-Out CV with scaler fitted inside each fold (no leakage).
    SVM is not included among the candidate models.
    exclude: list of model names to skip.
    Returns a DataFrame with per-fold metrics for each model.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.ensemble import RandomForestClassifier
    from xgboost import XGBClassifier
    from sklearn.preprocessing import StandardScaler
    from sklearn.model_selection import LeaveOneGroupOut
    from sklearn.metrics import (
        balanced_accuracy_score, f1_score,
        roc_auc_score, average_precision_score,
    )

    exclude = exclude or []

    all_factories = {
        "Logistic Regression": lambda: LogisticRegression(max_iter=1000, random_state=seed),
        "Random Forest":       lambda: RandomForestClassifier(random_state=seed),
        "XGBoost":             lambda: XGBClassifier(random_state=seed),
    }
    factories = {k: v for k, v in all_factories.items() if k not in exclude}

    feature_cols = [c for c in df.columns if c not in meta_cols and c != target_col]
    X      = df[feature_cols].values
    y      = df[target_col].values
    groups = df[group_col].values

    logo    = LeaveOneGroupOut()
    n_folds = logo.get_n_splits(groups=groups)
    records = []

    print(f"Running LOPO-CV: {n_folds} folds × {len(factories)} models\n")

    for fold_idx, (train_idx, test_idx) in enumerate(logo.split(X, y, groups)):
        patient = np.unique(groups[test_idx])[0]
        y_te    = y[test_idx]

        # Single-class test fold: metrics are undefined → store NaN
        if len(np.unique(y_te)) < 2:
            for name in factories:
                records.append({
                    "Fold":         fold_idx + 1,
                    "Patient":      patient,
                    "Model":        name,
                    "Balanced Acc": np.nan,
                    "F1 (macro)":   np.nan,
                    "AUC-ROC":      np.nan,
                    "AUC-PR":       np.nan,
                })
            print(f"  Fold {fold_idx + 1:2d}/{n_folds} | Patient: {patient:<10} | "
                  f"SKIPPED — only 1 class in test (n={len(y_te)}, "
                  f"classes={np.unique(y_te).tolist()})")
            continue

        X_tr, X_te = X[train_idx], X[test_idx]
        y_tr       = y[train_idx]

        sc       = StandardScaler()
        X_tr_s   = sc.fit_transform(X_tr)
        X_te_s   = sc.transform(X_te)

        for name, factory in factories.items():
            model = factory()
            model.fit(X_tr_s, y_tr)
            y_pred = model.predict(X_te_s)
            y_prob = model.predict_proba(X_te_s)[:, 1]

            records.append({
                "Fold":         fold_idx + 1,
                "Patient":      patient,
                "Model":        name,
                "Balanced Acc": balanced_accuracy_score(y_te, y_pred),
                "F1 (macro)":   f1_score(y_te, y_pred, average="macro"),
                "AUC-ROC":      roc_auc_score(y_te, y_prob),
                "AUC-PR":       average_precision_score(y_te, y_prob),
            })

        print(f"  Fold {fold_idx + 1:2d}/{n_folds} | Patient: {patient:<10} | done")

    print("\nCV complete.")
    return pd.DataFrame(records)


def summarize_lopo_cv(df_cv):
    """
    Prints mean ± std per model and plots boxplots across folds.
    """
    metrics    = ["Balanced Acc", "F1 (macro)", "AUC-ROC", "AUC-PR"]
    model_list = list(df_cv["Model"].unique())

    # Summary table (NaN folds excluded from mean/std automatically)
    rows = []
    for m in model_list:
        sub = df_cv[df_cv["Model"] == m]
        row = {"Model": m}
        for met in metrics:
            valid_n = sub[met].notna().sum()
            row[met] = f"{sub[met].mean():.4f} ± {sub[met].std():.4f}  (n={valid_n})"
        rows.append(row)
    summary = pd.DataFrame(rows).set_index("Model")

    print("=== LOPO-CV — Mean ± Std (NaN folds excluded) ===")
    print(summary.to_string())

    # Boxplot
    colors = ["#4C72B0", "#DD8452", "#55A868", "#C44E52"]
    fig, axes = plt.subplots(1, len(metrics), figsize=(14, 5))

    for ax, metric in zip(axes, metrics):
        # Drop NaN before plotting
        data = [df_cv[df_cv["Model"] == m][metric].dropna().values for m in model_list]
        bp   = ax.boxplot(data, patch_artist=True, widths=0.5)
        for patch, color in zip(bp["boxes"], colors[:len(model_list)]):
            patch.set_facecolor(color)
            patch.set_alpha(0.7)
        ax.set_xticks(range(1, len(model_list) + 1))
        ax.set_xticklabels([m.replace(" ", "\n") for m in model_list], fontsize=7)
        ax.set_title(metric, fontweight="bold")
        vals = np.concatenate(data)
        ax.set_ylim(max(0.5, vals.min() - 0.05), 1.02)
        ax.axhline(1.0, color="gray", linestyle="--", linewidth=0.7)

    plt.suptitle("LOPO-CV — Per-Patient Performance (12 folds)",
                 fontsize=12, fontweight="bold")
    plt.tight_layout()
    _save_fig("lopo_cv_summary_boxplots.png")
    plt.show()

    return summary


# ── Feature Selection ──────────────────────────────────────────────────────────

def lasso_feature_sweep(X_train, y_train, X_test, y_test, C_values=None, seed=42):
    """
    Sweeps L1 LR regularization C. For each value records:
    - number of non-zero coefficients (selected features)
    - Balanced Acc and AUC-ROC on test set
    Small C = strong regularization = fewer features selected.
    """
    from sklearn.metrics import balanced_accuracy_score, roc_auc_score

    if C_values is None:
        C_values = [0.001, 0.005, 0.01, 0.05, 0.1, 0.5, 1.0, 5.0]

    records = []
    for c in C_values:
        model = fit_l1_logreg(X_train, y_train, C=c, seed=seed)

        n_sel  = int((model.coef_[0] != 0).sum())
        y_pred = model.predict(X_test)
        y_prob = model.predict_proba(X_test)[:, 1]

        rec = {
            "C":            c,
            "N Features":   n_sel,
            "Balanced Acc": round(balanced_accuracy_score(y_test, y_pred), 4),
            "AUC-ROC":      round(roc_auc_score(y_test, y_prob), 4),
        }
        records.append(rec)
        print(f"  C={c:<6} → {n_sel:>4} features | "
              f"Balanced Acc={rec['Balanced Acc']:.4f} | AUC-ROC={rec['AUC-ROC']:.4f}")

    df = pd.DataFrame(records)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    axes[0].semilogx(df["C"], df["N Features"],
                     marker="o", color="#4C72B0", linewidth=2)
    axes[0].set_xlabel("C (log scale) — smaller = fewer features")
    axes[0].set_ylabel("Selected features")
    axes[0].set_title("L1 LR — Features selected vs. C")
    axes[0].grid(True, alpha=0.3)

    axes[1].semilogx(df["C"], df["Balanced Acc"],
                     marker="o", color="#DD8452", label="Balanced Acc", linewidth=2)
    axes[1].semilogx(df["C"], df["AUC-ROC"],
                     marker="s", color="#55A868", label="AUC-ROC", linewidth=2)
    axes[1].set_xlabel("C (log scale)")
    axes[1].set_ylabel("Score")
    axes[1].set_ylim(0.85, 1.02)
    axes[1].set_title("L1 LR — Performance vs. C")
    axes[1].legend()
    axes[1].grid(True, alpha=0.3)

    plt.suptitle("L1 Logistic Regression — Feature Selection Sweep",
                 fontsize=13, fontweight="bold")
    plt.tight_layout()
    _save_fig("lasso_feature_sweep.png")
    plt.show()

    return df


def get_rf_importance(X_train, y_train, seed=42):
    """Fits RF and returns features ranked by Gini importance (descending)."""
    from sklearn.ensemble import RandomForestClassifier

    model = RandomForestClassifier(random_state=seed)
    model.fit(X_train, y_train)

    return (pd.DataFrame({"Gene": X_train.columns,
                           "Importance": model.feature_importances_})
              .sort_values("Importance", ascending=False)
              .reset_index(drop=True))


def get_xgb_importance(X_train, y_train, seed=42):
    """Fits XGBoost and returns features ranked by gain importance (descending)."""
    from xgboost import XGBClassifier

    model = XGBClassifier(random_state=seed)
    model.fit(X_train, y_train)

    scores = model.get_booster().get_score(importance_type="gain")
    return (pd.DataFrame(list(scores.items()), columns=["Gene", "Importance"])
              .sort_values("Importance", ascending=False)
              .reset_index(drop=True))


def plot_top_genes(importance_df, title, top_n=25, color="#4C72B0"):
    """Horizontal bar chart of top-N genes by importance score."""
    top = importance_df.head(top_n)

    fig, ax = plt.subplots(figsize=(9, top_n * 0.32 + 1))
    ax.barh(top["Gene"][::-1], top["Importance"][::-1], color=color, edgecolor="white")
    ax.set_xlabel("Importance Score")
    ax.set_title(title, fontsize=12, fontweight="bold")
    plt.tight_layout()
    _save_fig(f"{_slugify(title)}.png")
    plt.show()


def performance_vs_nfeatures(X_train, y_train, X_test, y_test,
                              ranked_genes, label="RF", seed=42):
    """
    Trains LR on top-N features from a ranked gene list.
    Plots performance curve to show how many genes are sufficient.
    Returns a DataFrame with Balanced Acc and AUC-ROC per N.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import balanced_accuracy_score, roc_auc_score

    n_values = [1, 2, 3, 5, 10, 15, 20, 30, 50, 75,
                100, 150, 200, 300, 500, 750, 1000, 1500, 2000]
    n_values = [n for n in n_values if n <= len(ranked_genes)]

    records = []
    for n in n_values:
        genes  = [g for g in ranked_genes[:n]
                  if g in X_train.columns and g in X_test.columns]
        model  = LogisticRegression(max_iter=1000, random_state=seed)
        model.fit(X_train[genes], y_train)
        y_pred = model.predict(X_test[genes])
        y_prob = model.predict_proba(X_test[genes])[:, 1]

        records.append({
            "N Features":   n,
            "Balanced Acc": balanced_accuracy_score(y_test, y_pred),
            "AUC-ROC":      roc_auc_score(y_test, y_prob),
        })

    df = pd.DataFrame(records)
    peak_ba   = df["Balanced Acc"].max()
    threshold = peak_ba - 0.02

    fig, ax = plt.subplots(figsize=(11, 5))
    ax.semilogx(df["N Features"], df["Balanced Acc"],
                marker="o", color="#DD8452", label="Balanced Acc", linewidth=2)
    ax.semilogx(df["N Features"], df["AUC-ROC"],
                marker="s", color="#55A868", label="AUC-ROC", linewidth=2)
    ax.axhline(threshold, color="#DD8452", linestyle="--",
               linewidth=0.9, alpha=0.6, label=f"Balanced Acc peak −2%")

    ax.set_xlabel("Number of features (log scale)")
    ax.set_ylabel("Score")
    ax.set_ylim(0.6, 1.02)
    ax.set_title(f"Performance vs. N Features ({label} ranking → LR evaluation)",
                 fontsize=12, fontweight="bold")
    ax.legend()
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    _save_fig(f"performance_vs_nfeatures_{_slugify(label)}.png")
    plt.show()

    sat_row = df[df["Balanced Acc"] >= threshold].iloc[0]
    print(f"Balanced Acc within 2% of peak (≥ {threshold:.3f})"
          f" → achieved with {int(sat_row['N Features'])} features.")

    return df


def compare_selected_genes(gene_lists: dict, top_n=50):
    """
    Compares top-N gene lists across feature selection methods.
    Prints pairwise overlaps and the consensus set (genes in ALL methods).
    Returns the sorted consensus gene list.
    """
    sets  = {name: set(genes[:top_n]) for name, genes in gene_lists.items()}
    names = list(sets.keys())

    print(f"=== Top-{top_n} gene overlap across methods ===\n")

    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            common = sets[names[i]] & sets[names[j]]
            print(f"  {names[i]} ∩ {names[j]}: {len(common)} genes")

    consensus = sorted(set.intersection(*sets.values()))
    print(f"\n  Consensus ({len(names)} methods): {len(consensus)} genes")
    print(f"  → {consensus}")

    return consensus


# ── SHAP Interpretability ──────────────────────────────────────────────────────

def compute_shap_values(model, X, sample_size=None, seed=42):
    """
    Computes SHAP values for a tree-based model (RF/XGBoost) via TreeExplainer.
    sample_size: optional row subsample for speed on large datasets.
    Returns (explainer, shap_explanation); shap_explanation.values has shape (n_samples, n_features).
    For binary classifiers that return per-class values, keeps the positive class (1 = Activated).
    """
    import shap

    X_use = X.sample(n=sample_size, random_state=seed) if sample_size and sample_size < len(X) else X

    explainer = shap.TreeExplainer(model)
    shap_values = explainer(X_use)

    if shap_values.values.ndim == 3:
        shap_values = shap_values[:, :, 1]

    return explainer, shap_values


def plot_shap_summary(shap_values, title, max_display=25):
    """Beeswarm plot — shows both magnitude and direction of each gene's contribution."""
    import shap

    shap.plots.beeswarm(shap_values, max_display=max_display, show=False)
    plt.title(title, fontsize=12, fontweight="bold")
    plt.tight_layout()
    _save_fig(f"{_slugify(title)}.png")
    plt.show()


def get_shap_importance(shap_values):
    """Ranks genes by mean |SHAP value| (global importance). Returns sorted DataFrame."""
    mean_abs = np.abs(shap_values.values).mean(axis=0)
    return (pd.DataFrame({"Gene": shap_values.feature_names, "Importance": mean_abs})
              .sort_values("Importance", ascending=False)
              .reset_index(drop=True))
