from pathlib import Path
import ast
import hashlib
import json
import joblib
import re

import numpy as np
import pandas as pd
import torch
import torch.nn as nn

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch

ROOT = Path.cwd()

BASE = (
    ROOT / "results/neural_network/final_release"
    / "NN_FIGURE_PACKAGE_v1.0"
)

DEST = (
    ROOT / "results/neural_network/final_release"
    / "NN_FIGURE_PACKAGE_v1.3"
)

LOG = ROOT / "runtime_test_logs/NN-NETWORK-V13"

SOURCE = (
    ROOT / "scripts/neural_network/NN_07_08_validation.py"
)

FEATURE_LABELS = {
    "IFN_ALPHA": "IFN-alpha",
    "IFN_GAMMA": "IFN-gamma",
    "INFLAMMATION": "Inflammation",
    "TNFA_NFKB": "TNF-alpha–NF-κB",
    "COMPLEMENT": "Complement",
    "IL6_JAK_STAT3": "IL6–JAK–STAT3",
    "IL2_STAT5": "IL2–STAT5",
    "GLYCOLYSIS": "Glycolysis",
    "OXPHOS": "Oxidative phosphorylation",
    "TRANSLATION": "Translation"
}

EXPECTED = set(FEATURE_LABELS)

COLORS = {
    "IFN_ALPHA": "#4393C3",
    "IFN_GAMMA": "#4393C3",
    "INFLAMMATION": "#E69F00",
    "TNFA_NFKB": "#E69F00",
    "COMPLEMENT": "#E69F00",
    "IL6_JAK_STAT3": "#E69F00",
    "IL2_STAT5": "#E69F00",
    "GLYCOLYSIS": "#009E73",
    "OXPHOS": "#009E73",
    "TRANSLATION": "#9467BD"
}

POS = "#D55E00"
NEG = "#0072B2"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


print("=== LOCKED MODEL RECOVERY ===")

candidates = list(
    (ROOT / "results/neural_network").rglob(
        "PATHWAY_MLP.joblib"
    )
)

assert len(candidates) == 1, candidates

model_path = candidates[0]

# Verify the model against its original checksum.
model_hash = sha(model_path)

verified = False

for manifest in model_path.parent.glob("*SHA256*.txt"):
    for line in manifest.read_text().splitlines():
        fields = line.split()

        if len(fields) >= 2:
            if Path(fields[-1]).name == model_path.name:
                assert fields[0] == model_hash
                verified = True

assert verified, "Original model checksum not located"

print("Locked model:", model_path)
print("SHA256 verification: PASS")

# Recover custom PyTorch class definitions, if required
# for deserialization.

tree = ast.parse(SOURCE.read_text())

for node in tree.body:
    if isinstance(node, ast.ClassDef):
        try:
            fragment = ast.Module(
                body=[node],
                type_ignores=[]
            )

            exec(
                compile(
                    ast.fix_missing_locations(fragment),
                    str(SOURCE),
                    "exec"
                ),
                globals()
            )

            import __main__
            setattr(__main__, node.name, globals()[node.name])

        except Exception:
            pass

locked = joblib.load(model_path)

print("Serialized object:", type(locked).__name__)

if isinstance(locked, dict):
    print("Model artifact keys:", list(locked))


def walk(obj, name="model", depth=0):
    if depth > 8:
        return

    yield name, obj

    if isinstance(obj, nn.Module):
        yield from walk(
            obj.state_dict(),
            name + ".state_dict",
            depth + 1
        )

    elif isinstance(obj, dict):
        for k, v in obj.items():
            yield from walk(
                v,
                name + "." + str(k),
                depth + 1
            )

    elif isinstance(obj, (tuple, list)):
        for i, v in enumerate(obj):
            yield from walk(
                v,
                name + "." + str(i),
                depth + 1
            )


objects = list(walk(locked))


def as_array(obj):
    if isinstance(obj, torch.Tensor):
        return obj.detach().cpu().numpy()

    if isinstance(obj, np.ndarray):
        return obj

    return None


def recover_matrix(shape):
    matches = []

    for name, obj in objects:
        arr = as_array(obj)

        if arr is not None and arr.shape == shape:
            if not any(
                np.array_equal(arr, x[1])
                for x in matches
            ):
                matches.append((name, arr))

    assert len(matches) == 1, (
        shape,
        [x[0] for x in matches]
    )

    return matches[0]


w1_name, W1 = recover_matrix((4, 10))
w2_name, W2 = recover_matrix((1, 4))

assert np.isfinite(W1).all()
assert np.isfinite(W2).all()

print("Input-hidden:", w1_name, W1.shape)
print("Hidden-output:", w2_name, W2.shape)

# Verify feature order from serialized metadata,
# or an explicit feature-list definition in training code.

feature_candidates = []

for name, obj in objects:
    if isinstance(obj, (list, tuple, np.ndarray)):
        if len(obj) == 10:
            try:
                values = list(obj)

                if all(isinstance(x, str) for x in values):
                    if set(values) == EXPECTED:
                        feature_candidates.append(
                            (name, values)
                        )
            except TypeError:
                pass

if not feature_candidates:

    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):

            try:
                values = ast.literal_eval(node.value)
            except Exception:
                continue

            if isinstance(values, (list, tuple)):
                if len(values) == 10:
                    if all(isinstance(x, str) for x in values):
                        if set(values) == EXPECTED:
                            feature_candidates.append(
                                (
                                    "training_script:"
                                    + str(node.lineno),
                                    list(values)
                                )
                            )


print("\n=== SCALER-BASED FEATURE ORDER RECOVERY ===")

feature_root = ROOT / "results/neural_network/features"

d_files = list(feature_root.rglob(
    "DALLAS_PATHWAY_FEATURES_v1.0.tsv"
))

l_files = list(feature_root.rglob(
    "LONDON_PATHWAY_FEATURES_v1.0.tsv"
))

assert len(d_files) == 1, d_files
assert len(l_files) == 1, l_files

df_d = pd.read_csv(d_files[0], sep="\t")
df_l = pd.read_csv(l_files[0], sep="\t")

assert len(df_d) == 107
assert len(df_l) == 41

assert EXPECTED.issubset(df_d.columns)
assert EXPECTED.issubset(df_l.columns)

scaler = locked["scaler"]

assert hasattr(scaler, "mean_")
assert hasattr(scaler, "var_")
assert len(scaler.mean_) == 10

statistics = {}

for feature in sorted(EXPECTED):

    values = df_d[feature].to_numpy(dtype=float)

    assert np.isfinite(values).all()

    statistics[feature] = (
        values.mean(),
        values.var(ddof=0)
    )

FEATURES = []
recovery_records = []

for index in range(10):

    mean = float(scaler.mean_[index])
    variance = float(scaler.var_[index])

    matches = []

    for feature, (fm, fv) in statistics.items():

        if (
            np.isclose(
                fm, mean,
                rtol=1e-5,
                atol=1e-8
            )
            and np.isclose(
                fv, variance,
                rtol=1e-5,
                atol=1e-8
            )
        ):
            matches.append(feature)

    assert len(matches) == 1, (
        index, mean, variance, matches
    )

    feature = matches[0]

    FEATURES.append(feature)

    recovery_records.append({
        "input_index": index,
        "pathway": feature,
        "locked_scaler_mean": mean,
        "locked_scaler_variance": variance,
        "Dallas_feature_mean": statistics[feature][0],
        "Dallas_feature_variance": statistics[feature][1],
        "status": "UNIQUE_MATCH"
    })

    print(
        index,
        feature,
        "MEAN_AND_VARIANCE_MATCH"
    )

assert len(set(FEATURES)) == 10
assert set(FEATURES) == EXPECTED

if hasattr(scaler, "feature_names_in_"):

    original_names = list(scaler.feature_names_in_)

    assert original_names == FEATURES

print("SCALER_FEATURE_ORDER=PASS")

print("\n=== LOCKED PREDICTION REPRODUCTION ===")

model = locked["model"]

model.eval()

if hasattr(scaler, "feature_names_in_"):

    X = scaler.transform(df_l[FEATURES])

else:

    X = scaler.transform(
        df_l[FEATURES].to_numpy(dtype=float)
    )

parameter = next(model.parameters())

with torch.no_grad():

    tensor = torch.as_tensor(
        X,
        dtype=parameter.dtype,
        device=parameter.device
    )

    logits = model(tensor).reshape(-1)

    probabilities = torch.sigmoid(
        logits
    ).cpu().numpy()

assert len(probabilities) == 41
assert np.isfinite(probabilities).all()

prediction_file = (
    ROOT / "runtime_test_logs/NN-07-08"
    / "LONDON_LOCKED_PREDICTIONS.tsv"
)

assert prediction_file.exists(), prediction_file

reference = pd.read_csv(
    prediction_file,
    sep="\t"
)

print("Prediction columns:", list(reference.columns))

# Identify the MLP prediction rows.

for column in reference.columns:

    mask = reference[column].astype(str).eq(
        "PATHWAY_MLP"
    )

    if mask.any():

        reference = reference[mask].copy()
        print("Model column:", column)
        break

# Find GEO accession columns without assuming
# the column header.

def find_accession_column(frame):

    candidates = []

    for column in frame.columns:

        values = frame[column].astype(str)

        fraction = values.str.fullmatch(
            r"GSM\d+"
        ).mean()

        if fraction == 1.0:
            candidates.append(column)

    assert candidates, (
        "GEO accession column not found",
        list(frame.columns)
    )

    first = candidates[0]

    for other in candidates[1:]:

        assert frame[first].astype(str).equals(
            frame[other].astype(str)
        )

    return first

london_id = find_accession_column(df_l)
reference_id = find_accession_column(reference)

reproduced = pd.Series(
    probabilities,
    index=df_l[london_id].astype(str)
)

assert reproduced.index.is_unique

reference[reference_id] = (
    reference[reference_id].astype(str)
)

reference = reference[
    reference[reference_id].isin(
        reproduced.index
    )
].copy()

assert reference[reference_id].nunique() == 41

expected = reproduced.loc[
    reference[reference_id]
].to_numpy()

matches = []

for column in reference.columns:

    values = pd.to_numeric(
        reference[column],
        errors="coerce"
    ).to_numpy(dtype=float)

    if not np.isfinite(values).all():
        continue

    difference = np.abs(values - expected)

    if difference.max() <= 5.1e-5:

        matches.append((
            column,
            float(difference.max()),
            float(difference.mean())
        ))

assert matches, (
    "Locked London predictions were not reproduced",
    list(reference.columns)
)

matches.sort(key=lambda x: x[1])

score_column, max_error, mean_error = matches[0]

print("Matched stored score column:", score_column)
print("London samples verified:", 41)
print("Maximum absolute score difference:", max_error)
print("Mean absolute score difference:", mean_error)

print("LOCKED_PREDICTION_REPRODUCTION=PASS")

LOG.mkdir(parents=True, exist_ok=True)

pd.DataFrame(recovery_records).to_csv(
    LOG / "FEATURE_ORDER_VERIFICATION.tsv",
    sep="\t",
    index=False
)

prediction_audit = pd.DataFrame({
    "sample_id": reference[reference_id],
    "stored_score": pd.to_numeric(
        reference[score_column]
    ),
    "reproduced_score": expected
})

prediction_audit["absolute_difference"] = np.abs(
    prediction_audit["stored_score"]
    - prediction_audit["reproduced_score"]
)

prediction_audit.to_csv(
    LOG / "LOCKED_PREDICTION_REPRODUCTION.tsv",
    sep="\t",
    index=False
)



print("\n=== VERIFIED FEATURE ORDER ===")

for i, feature in enumerate(FEATURES):
    print(i, feature)

ig = pd.read_csv(
    BASE / "tables/INTEGRATED_GRADIENTS_SUMMARY.tsv",
    sep="\t"
)

london = ig[
    ig["cohort"].eq("LONDON_LOCKED")
].set_index("feature")

dallas = ig[
    ig["cohort"].eq("DALLAS_OOF")
].set_index("feature")

assert set(london.index) == EXPECTED
assert set(dallas.index) == EXPECTED

importance = london.loc[
    FEATURES, "mean_absolute_IG"
].to_numpy(dtype=float)

assert np.isfinite(importance).all()
assert (importance >= 0).all()
assert importance.max() > 0

weights = []

for j in range(4):
    for i, feature in enumerate(FEATURES):
        weights.append({
            "source": feature,
            "target": f"H{j+1}",
            "layer": "input_hidden",
            "weight": float(W1[j, i])
        })

for j in range(4):
    weights.append({
        "source": f"H{j+1}",
        "target": "IAV_classification_logit",
        "layer": "hidden_output",
        "weight": float(W2[0, j])
    })

edges = pd.DataFrame(weights)

assert len(edges) == 44

LOG.mkdir(parents=True, exist_ok=True)

edges.to_csv(
    LOG / "LOCKED_MLP_EDGE_WEIGHTS.tsv",
    sep="\t",
    index=False
)

pd.DataFrame({
    "pathway": FEATURES,
    "input_index": range(10),
    "London_locked_mean_absolute_IG": importance
}).to_csv(
    LOG / "LOCKED_MLP_NODE_ATTRIBUTION.tsv",
    sep="\t",
    index=False
)

MAX_W = edges["weight"].abs().max()

assert MAX_W > 0



def draw_network(ax):

    ax.clear()

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_axis_off()

    ax.set_title(
        "C   Weighted neural-network architecture",
        loc="left",
        fontweight="bold",
        pad=16
    )

    xin = 0.34
    xhidden = 0.65
    xout = 0.92

    yin = np.linspace(0.87, 0.23, 10)
    yh = np.linspace(0.80, 0.29, 4)
    yo = 0.545

    connections = []

    for i in range(10):
        for j in range(4):

            connections.append((
                xin, yin[i],
                xhidden, yh[j],
                W1[j, i]
            ))

    for j in range(4):

        connections.append((
            xhidden, yh[j],
            xout, yo,
            W2[0, j]
        ))

    assert len(connections) == 44

    # Preserve all fitted weights.
    # Improve visibility without altering the values.

    for x1, y1, x2, y2, weight in sorted(
        connections,
        key=lambda v: abs(v[-1])
    ):

        strength = abs(weight) / MAX_W

        ax.plot(
            [x1, x2],
            [y1, y2],
            color=POS if weight >= 0 else NEG,
            linewidth=0.45 + 3.5 * strength,
            alpha=0.40 + 0.50 * strength,
            solid_capstyle="round",
            zorder=1
        )

    # Input-node areas remain monotonically scaled
    # by the original locked London attributions.

    sizes = 125 + 520 * (
        importance / importance.max()
    )

    for i, feature in enumerate(FEATURES):

        ax.scatter(
            xin, yin[i],
            s=sizes[i],
            color=COLORS[feature],
            edgecolor="white",
            linewidth=1.2,
            zorder=4
        )

        label = FEATURE_LABELS[feature]

        if feature == "OXPHOS":

            label = "Oxidative\nphosphorylation"

        elif feature == "TNFA_NFKB":

            label = "TNF–NF-κB"

        ax.text(
            0.285,
            yin[i],
            label,
            ha="right",
            va="center",
            fontsize=15,
            fontweight="bold",
            linespacing=1.0
        )

    # Hidden ReLU units

    for j in range(4):

        ax.scatter(
            xhidden, yh[j],
            s=850,
            color="#E5DAF3",
            edgecolor="#7054A0",
            linewidth=1.8,
            zorder=5
        )

        ax.text(
            xhidden,
            yh[j],
            f"H{j+1}",
            ha="center",
            va="center",
            fontsize=15,
            fontweight="bold",
            zorder=6
        )

    # Single classification output

    ax.scatter(
        xout, yo,
        s=1550,
        color="#DDE9EF",
        edgecolor="#34495E",
        linewidth=1.8,
        zorder=5
    )

    ax.text(
        xout,
        yo,
        "IAV\nlogit",
        ha="center",
        va="center",
        fontsize=13,
        fontweight="bold",
        zorder=6
    )

    for x, label in [
        (xin, "Pathways"),
        (xhidden, "ReLU units"),
        (xout, "Output")
    ]:

        ax.text(
            x, 0.96,
            label,
            ha="center",
            fontsize=15,
            fontweight="bold"
        )

    # Legend 1: connection weights

    edge_handles = [
        Line2D(
            [0], [0],
            color=POS,
            lw=3,
            label="Positive weight"
        ),
        Line2D(
            [0], [0],
            color=NEG,
            lw=3,
            label="Negative weight"
        )
    ]

    edge_legend = ax.legend(
        handles=edge_handles,
        loc="center",
        bbox_to_anchor=(0.55, 0.145),
        ncol=2,
        frameon=False,
        fontsize=12,
        handlelength=2.0
    )

    ax.add_artist(edge_legend)

    # Legend 2: biological pathway categories

    category_handles = []

    for color, label in [
        ("#4393C3", "Interferon"),
        ("#E69F00", "Immune"),
        ("#009E73", "Metabolism"),
        ("#9467BD", "Translation")
    ]:

        category_handles.append(
            Line2D(
                [0], [0],
                marker="o",
                linestyle="None",
                markerfacecolor=color,
                markeredgecolor="white",
                markersize=10,
                label=label
            )
        )

    ax.legend(
        handles=category_handles,
        loc="center",
        bbox_to_anchor=(0.55, 0.085),
        ncol=4,
        frameon=False,
        fontsize=11,
        handlelength=0.8,
        columnspacing=0.9
    )

    ax.text(
        0.55,
        0.025,
        "Edge width: |weight|; input area scaled by London |IG|",
        ha="center",
        va="center",
        fontsize=11
    )

    return ax



def export(fig, stem):

    directory = DEST / "figures"
    directory.mkdir(parents=True, exist_ok=True)

    for extension in ("pdf", "svg", "png"):

        options = dict(
            bbox_inches="tight",
            facecolor="white"
        )

        if extension == "png":
            options["dpi"] = 600

        fig.savefig(
            directory / f"{stem}.{extension}",
            **options
        )


def export_additional_figures():

    # Standalone vector network for future layout changes.
    fig, ax = plt.subplots(figsize=(11, 8))
    draw_network(ax)

    ax.set_title(
        "Weighted neural-network architecture",
        loc="left",
        fontsize=20,
        fontweight="bold",
        pad=16
    )

    export(fig, "NN_Standalone_Weighted_Network_v1.3")
    plt.close(fig)

    # Retain the original numerical attribution results.

    order = dallas["mean_absolute_IG"].sort_values(
        ascending=False
    ).index.tolist()

    y = np.arange(len(order))

    fig, ax = plt.subplots(figsize=(10, 7))

    ax.barh(
        y - 0.18,
        dallas.loc[order, "mean_absolute_IG"],
        height=0.32,
        color="#0072B2",
        label="Dallas out-of-fold"
    )

    ax.barh(
        y + 0.18,
        london.loc[order, "mean_absolute_IG"],
        height=0.32,
        color="#D55E00",
        label="London locked model"
    )

    ax.set_yticks(
        y,
        [FEATURE_LABELS[f] for f in order],
        fontsize=13,
        fontweight="bold"
    )

    ax.invert_yaxis()

    ax.set_xlabel(
        "Mean absolute integrated gradient",
        fontsize=15,
        fontweight="bold"
    )

    ax.set_title(
        "Neural-network pathway attribution",
        loc="left",
        fontsize=18,
        fontweight="bold",
        pad=16
    )

    ax.legend(frameon=False, fontsize=11)

    ax.spines[["top", "right"]].set_visible(False)

    ax.grid(
        axis="x",
        alpha=0.15
    )

    ax.set_axisbelow(True)

    export(
        fig,
        "NN_Supplementary_Attribution_v1.3"
    )

    plt.close(fig)

    print("Additional figures exported")


print("\n=== NETWORK VERIFICATION ===")

print("Input nodes:", len(FEATURES))
print("Hidden nodes:", W1.shape[0])
print("Output nodes:", W2.shape[0])
print("Total weighted edges:", len(edges))
print("Positive edges:", int((edges.weight > 0).sum()))
print("Negative edges:", int((edges.weight < 0).sum()))
print("Zero edges:", int((edges.weight == 0).sum()))

summary = {
    "model_sha256": model_hash,
    "model_checksum_verified": True,
    "feature_order_verified": True,
    "input_nodes": 10,
    "hidden_nodes": 4,
    "output_nodes": 1,
    "weighted_edges": 44,
    "IG_source": "LONDON_LOCKED",
    "model_retraining_performed": False,
    "external_model_tuning_performed": False,
    "artificial_weights_used": False
}

(LOG / "NETWORK_SUMMARY.json").write_text(
    json.dumps(summary, indent=2)
)

