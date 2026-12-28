import json
import os

# Disable oneDNN optimizations BEFORE importing TensorFlow so the setting takes effect
os.environ["TF_ENABLE_ONEDNN_OPTS"] = "0"

import numpy as np
import tensorflow as tf
import tifffile as tiff


def load_n2v_norm_stats(saved_model_dir):
    """Load (mean, std) from N2V config.json or BioImage.IO rdf.yaml if present."""
    parent_dir = os.path.dirname(os.path.normpath(saved_model_dir))
    for candidate in (
        os.path.join(saved_model_dir, "config.json"),
        os.path.join(parent_dir, "config.json"),
    ):
        if os.path.isfile(candidate):
            with open(candidate, "r", encoding="utf-8") as fh:
                cfg = json.load(fh)
            means = cfg.get("means")
            stds = cfg.get("stds")
            if means and stds:
                return float(means[0]), float(stds[0])
    rdf_path = os.path.join(parent_dir, "rdf.yaml")
    if os.path.isfile(rdf_path):
        try:
            import yaml

            with open(rdf_path, "r", encoding="utf-8") as fh:
                rdf = yaml.safe_load(fh)
            for inp in rdf.get("inputs", []):
                for step in inp.get("preprocessing", []):
                    if "zero_mean_unit_variance" in step:
                        kw = step["zero_mean_unit_variance"].get("kwargs", {})
                        mean = kw.get("mean")
                        std = kw.get("std")
                        if mean is not None and std is not None:
                            m = mean[0] if isinstance(mean, list) else mean
                            s = std[0] if isinstance(std, list) else std
                            return float(m), float(s)
        except Exception as exc:
            print(f"Warning: could not parse {rdf_path}: {exc}")
    return None, None


# Correct Model Path (Ensure it points to the unzipped folder containing `saved_model.pb`)
model_path = r"D:\Gokul\2024-Widefield\data\n2v_model\n2v-7722266211490665587.bioimage.io\tf_saved_model_bundle"

# Input & Output Paths
input_stack_path = r"D:\Gokul\2024-Widefield\data\motion_corrected_rigid\motion_corrected_preprocessed_fish5_good-definiteLearner_.tif"
output_stack_folder = r"D:\Gokul\2024-Widefield\data\n2v_denoised"

# Ensure output folder exists
os.makedirs(output_stack_folder, exist_ok=True)

# Define Output File Path
output_stack_path = os.path.join(output_stack_folder, "n2v-denoised_motion_corrected_preprocessed_fish5_good-definiteLearner_.tif")

# Load N2V Model
print("Loading N2V model...")
model = tf.saved_model.load(model_path)
predict_fn = model.signatures["serving_default"]

# Load Input Image Stack
print(f"Loading input stack from: {input_stack_path}")
stack = tiff.imread(input_stack_path).astype(np.float32)

# Normalize input and denormalize output using model stats (fallback to stack mean/std)
norm_mean, norm_std = load_n2v_norm_stats(model_path)
if norm_mean is None or norm_std is None:
    norm_mean = float(np.mean(stack))
    norm_std = float(np.std(stack))
    print(f"Using stack statistics for N2V normalization: mean={norm_mean:.4f}, std={norm_std:.4f}")
else:
    print(f"Loaded N2V model normalization stats: mean={norm_mean:.4f}, std={norm_std:.4f}")
if norm_std == 0:
    norm_std = 1.0

# Ensure Stack is 5D: [batch, z, y, x, channel]
if stack.ndim == 3:
    stack = np.expand_dims(stack, axis=-1)  # Add channel dimension if missing
stack = np.expand_dims(stack, axis=0)  # Add batch dimension

# Process full stack in chunks of `batch_size` along Z, reflect-padding any trailing partial chunk
batch_size = 4  # Adjust if needed (must match model requirements!)
z_slices = stack.shape[1]
denoised_stack = np.zeros_like(stack)

print(f"Running N2V prediction across all {z_slices} slices in chunks of {batch_size}...")
for i in range(0, z_slices, batch_size):
    chunk = stack[:, i:i + batch_size, :, :, :]
    rem = chunk.shape[1]
    if rem < batch_size:
        pad_z = batch_size - rem
        pad_mode = "reflect" if rem > 1 else "edge"
        chunk = np.pad(chunk, ((0, 0), (0, pad_z), (0, 0), (0, 0), (0, 0)), mode=pad_mode)

    print(f"Processing slices {i+1} to {i+rem}/{z_slices}")
    chunk_norm = (chunk - norm_mean) / norm_std
    denoised_norm = predict_fn(tf.convert_to_tensor(chunk_norm))["output_0"].numpy()
    denoised_chunk = denoised_norm * norm_std + norm_mean

    denoised_stack[:, i:i + rem, :, :, :] = denoised_chunk[:, :rem, :, :, :]

# Save Output Stack
print(f"Saving denoised stack to: {output_stack_path}")
tiff.imwrite(output_stack_path, np.squeeze(denoised_stack).astype(np.float32))

print(" N2V Denoising Complete!")