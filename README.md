[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.17162471-0A7BBB?logo=zenodo&logoColor=white)](https://doi.org/10.5281/zenodo.22283475)

# Widefield Calcium Analysis Toolbox (WIDE-CAT)

<div align="center">
  <img src="imgs/logo.png" alt="logo10" width="400"/>
</div>

---

## Overview

This repository contains code for conducting **volumetric widefield calcium imaging** synchronized with **sensory stimulation**, together with a portable preprocessing, signal-extraction, and voxel-level analysis pipeline. The acquisition system uses a piezo-driven objective (via NI DAQ), TTL-triggered camera, and Pygame-based stimulus delivery to keep visual stimulation synchronized with volumetric acquisition. An example time-lapse acquisition from a mid-layer (~100 µm deep in the brain tissue) of a volumetric whole-brain stack from a larval fish is shown below:

<div align="center">
  <img src="sample/brain-sample.gif" alt="Sample Timelapse" width="300"/>
</div>

Once raw volumetric imaging data are acquired, the pipeline performs spatial binning and plane-wise rigid motion correction (NoRMCorre), 3D Richardson–Lucy deconvolution, circular-ROI voxel signal extraction, and downstream Python ΔF/F processing, split-block response evaluation, and common-phase 3D cluster-permutation testing.

<div align="center">
  <img src="imgs/pipeline.png" alt="pipeline" width="600"/>
</div>

---

## Pipeline Structure

1. **Acquisition (`acquisition_scripts/`)**
   - `A01_zero.py` — resets piezo stage position.
   - `A02_triggerScope_visualStim.py` — synchronized piezo z-stack acquisition, NI DAQ camera triggering (`PFI0`), and non-blocking Pygame visual stimulus presentation.

2. **Preprocessing (`preprocess/`)**
   - `Z01_preprocessPipeline_bin_sub_MC_.m` — 2×2 spatial binning and plane-wise rigid motion correction using vendored NoRMCorre (`utility/NoRMCorre-master/`), writing `*_motion_corrected.mat` and `*_motion_metrics.mat`.
   - `Z02_rl_parDeconvol.m` — parallel 3D Richardson–Lucy deconvolution (`deconvlucy`) with symmetric XY padding and PSF validation, writing `*_rl_deconvolved.mat`.

3. **Calcium Signal Extraction (`ca_analysis_scripts/`)**
   - `Z01_ca_pipeline_lnm_batch.m` (with helpers `compute_stim_timing.m`, `segment_hexagonal_rois.m`, `extract_roi_signals_parallel.m`, `extract_bg_signal.m`, `subtract_background_from_signals.m`) — draws or loads brain and background masks, generates circular ROIs (`r = 7` px) per plane, extracts per-plane ROI and background traces, and saves `roi_signals_corrected.mat`, `hex_rois.mat`, `brain_mask.mat`, `bg_mask.mat`, `stim_slices.mat`, and `mean_volume.mat` inside each recording's `dfF/` folder.

4. **Downstream ΔF/F & 3D Cluster Analysis (`ca_analysis_scripts/`)**
   - `widecat_io.py` — loads MATLAB v7 / v7.3 extraction outputs, reconstructs pre-subtraction fluorescence in explicit `(volumes, planes, rois)` layout, computes native 3D voxel centroids (`xyz_um`), and extracts scheduled stimulus onsets.
   - `widecat_stats.py` — computes signed ΔF/F₀ (%) relative to time-median pre-subtraction fluorescence, centered moving-mean detrending, plane-wise motion and background nuisance regression, per-plane interior-voxel median subtraction, split-block held-out cross-validation, and Parseval-identity common-phase 3D cluster-permutation testing.
   - `run_widecat_analysis.py` — standalone CLI to run the full downstream analysis on any extracted `dfF/` recording directory.

---

## Usage

### MATLAB Preprocessing & Signal Extraction

Requires MATLAB with the Image Processing and Parallel Computing Toolboxes. Run from the repository root with your own input and output directories:

```matlab
addpath(fullfile(pwd, 'preprocess'), fullfile(pwd, 'ca_analysis_scripts'));

% 1. Spatial binning and plane-wise rigid motion correction
Z01_preprocessPipeline_bin_sub_MC_('path/to/raw_recordings', 'path/to/motion_corrected');

% 2. 3D Richardson-Lucy deconvolution (supply your calibrated PSF TIFF)
Z02_rl_parDeconvol('path/to/motion_corrected', 'path/to/rl_deconvolved', 'path/to/psf.tif');

% 3. Brain/background mask selection and per-plane ROI signal extraction
%    Pass a single argument for interactive mask drawing, or pass an optional
%    second argument pointing to saved <recording>/dfF/{brain_mask,bg_mask}.mat files.
Z01_ca_pipeline_lnm_batch('path/to/rl_deconvolved');
```

### Python Downstream Analysis

Install analysis dependencies from the repository root:

```bash
python -m pip install -r requirements.txt
```

Run ΔF/F preprocessing, split-block held-out evaluation, and common-phase 3D cluster-permutation analysis on an extracted recording:

```bash
python ca_analysis_scripts/run_widecat_analysis.py \
    --dff-dir path/to/rl_deconvolved/<recording>/dfF \
    --motion-metrics path/to/motion_corrected/<recording>/<recording>_motion_metrics.mat \
    --out path/to/output_dir
```

Run unit tests:

```bash
python -m unittest discover -s tests -v
```

### Optional Denoising & Optical Sectioning

For optional deep-learning denoising or dark-based optical sectioning prior to deconvolution, see the upstream toolboxes:

- **Dark-based optical sectioning:** https://github.com/Cao-ruijie/Dark-sectioning
- **DeepCAD-RT:** https://github.com/cabooster/DeepCAD-RT
- **Noise2Void (N2V):** https://github.com/juglab/n2v

---

## Optical Path

The optical path of the widefield setup is shown below:

<div align="center">
  <img src="imgs/optical_path.png" alt="Imaging Diagram" width="400"/>
</div>

`simulated using the ray optics simulator: Tu, Y.-T., et al. (2016). Ray Optics Simulation. Zenodo. (https://doi.org/10.5281/zenodo.6386611)`

---

## Hardware Components

- **Objective**: Thorlabs TL10X-2P (10X, NA 0.50)
- **Tube Lens**: Thorlabs TTL200-A (f = 200 mm)
- **Camera**: Hamamatsu ORCA-Flash4.0 (C13440-20CU, 6.5 µm pixels) (inexpensive alternatives with hardware triggering and similar pixel size should suffice; this model was used due to availability at the time)
- **Illumination**: EKB DLP-based light engine (cheaper light sources can be used; this DLP engine was chosen to enable DMD-based structured illumination for optional super-resolution imaging)
- **Z-Scanning**: Thorlabs PPC001 Piezo Controller
- **DAQ**: National Instruments
- **Visual Stimulus**: Optoma DLP projector
- **Auditory Stimulus**: amplifier and speaker

## Wiring Overview

| DAQ Channel | Connected To               | Function                        |
| ----------- | -------------------------- | ------------------------------- |
| `ao0`       | EXT IN (Piezo Controller)  | Drives piezo Z position         |
| `ao1`       | Oscilloscope (Optional)    | Mirrors piezo command signal    |
| `ai0`       | EXT OUT (Piezo Controller) | Reads piezo feedback (optional) |
| `PFI0`      | Camera trigger input       | Triggers camera per z-plane     |

---

## Application

Used for calcium imaging with synchronized sensory stimulation to study stimulus-response and circuit dynamics.

Here is an example of a small fraction of voxels identified to be locked in activity with a sound stimulus (L illustrates the position of the voxels on the brain mask and R shows the activity trace of these voxels wrt to the stimulation. Brain volumes acquired at ~0.5 Hz):

<div align="center">
  <img src="imgs/traces1.png" alt="traces" width="400"/>
</div>

Below is an example of a computationally enhanced maximum intensity projection of a volumetric brain stack from the same larval fish as above (L is the raw stack and R is the enhanced stack):

<div align="center">
  <img src="imgs/mip.png" alt="MIP" width="400"/>
</div>

---

## Author

Developed by Gokul Rajan. Orger Lab, Champalimaud Foundation.

---

## Citation

Rajan, G. (2025). WIDE-CAT: Widefield Calcium Analysis Toolbox (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.17162471

---

## Acknowledgement

This was developed at the Champalimaud Foundation in the Vision to Action Laboratory of Michael B. Orger. Thanks to Adrien Jouary for useful discussions on the optical setup.

---

## References

Cao, R., Li, Y., Zhou, Y. et al. Dark-based optical sectioning assists background removal in fluorescence microscopy. Nat Methods (2025). https://doi.org/10.1038/s41592-025-02667-6

Eftychios A. Pnevmatikakis and Andrea Giovannucci, NoRMCorre: An online algorithm for piecewise rigid motion correction of calcium imaging data, Journal of Neuroscience Methods, vol. 291, pp 83-94, 2017; doi: https://doi.org/10.1016/j.jneumeth.2017.07.031

Krull, A., Buchholz, T.-O. & Jug, F. Noise2Void: Learning denoising from single noisy images. Proc. IEEE Conf. Comput. Vis. Pattern Recognit., 2129–2137 (2019).

Lucy, L. B. An iterative technique for the rectification of observed distributions. Astron. J. 79, 745 (1974). https://doi.org/10.1086/111605

Maris, E. & Oostenveld, R. Nonparametric statistical testing of EEG- and MEG-data. J. Neurosci. Methods 164, 177–190 (2007). https://doi.org/10.1016/j.jneumeth.2007.03.024

Prichard, D. & Theiler, J. Generating surrogate data for time series with several simultaneously measured variables. Phys. Rev. Lett. 73, 951–954 (1994). https://doi.org/10.1103/PhysRevLett.73.951

Richardson, W. H. Bayesian-based iterative method of image restoration. J. Opt. Soc. Am. 62, 55–59 (1972). https://doi.org/10.1364/JOSA.62.000055

Tu, Y.-T., et al. (2016). Ray Optics Simulation. Zenodo. https://doi.org/10.5281/zenodo.6386611

Xinyang Li, Yixin Li, Yiliang Zhou, et al. Real-time denoising enables high-sensitivity fluorescence time-lapse imaging beyond the shot-noise limit. Nat. Biotechnol. (2022). https://doi.org/10.1038/s41587-022-01450-8

Xinyang Li, Guoxun Zhang, Jiamin Wu, et al. Reinforcing neuron extraction and spike inference in calcium imaging using deep self-supervised denoising. Nat. Methods 18, 1395–1400 (2021). https://doi.org/10.1038/s41592-021-01225-0

---

## License

WIDE-CAT is licensed under the GNU General Public License v3.0.  
See the [LICENSE](./LICENSE) file for details.
