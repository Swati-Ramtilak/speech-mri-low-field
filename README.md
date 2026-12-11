# Speech MRI at 0.55T

Code for evaluating whether the lower air–tissue off-resonance and longer T2* at 0.55 T with standard gradients (12 mT/m, 30 T/m/s) permit long spiral readouts for dynamic mid-sagittal speech MRI, relative to 3 T with high-performance gradients (45 mT/m, 200 T/m/s) [1].

## Repository structure

```
speech-mri-low-field/
├── Code/       BART-based gridding reconstruction for Cartesian and non-Cartesian (spiral)
│               data, and constrained reconstruction with temporal regularization
├── figures/    Figures used in this README
├── Data/       Not included in the repository (see Data below)
└── README.md
```

## Data

The raw k-space data are on Figshare: **[doi:10.6084/m9.figshare.35297578](https://doi.org/10.6084/m9.figshare.35297578.v1)** [2]

Download the data into a `Data/` folder in the repository root. Git ignores this folder. Each spiral `.mat` file contains:

| Variable | Size | Description |
|---|---|---|
| `kdata` | readout × coils × arms | k-space data (complex) |
| `k` | readout × arms | trajectory (complex: real = kx, imag = ky) |
| `dcf` | readout × arms | density compensation |

## Workflow

### 1. Sustained /a/

**(a) Reconstruction.** Gridding reconstruction of the Cartesian reference and the four fully sampled spiral regimes (27, 16, 11 and 9 arms).

**(b) Preprocessing.** Cartesian images were cropped from 96 × 96 to the central 88 × 88 to match the spiral matrix, without resampling. Four corresponding anatomical landmarks were then selected manually on the spiral and Cartesian images: the anterior tubercle of the atlas (C1 vertebra), the inferior border of the mandibular body, the hard palate and the anterior maxillary dentition. The articulators, including the jaw, move little during a sustained vowel, so these landmarks were stable between acquisitions. A transform was estimated from the landmark pairs and applied to the spiral images with cubic interpolation (`imwarp`).

![Registered Cartesian and spiral images at 0.55T and 3T](figures/registration.png)

*Registered Cartesian and spiral (27, 16, 11, 9 arms) images at 0.55T and 3T, with tongue (red) and palatal–pharyngeal wall (green) contours.*

**(c) Airway contour segmentation.** The tongue surface and the palatal–pharyngeal wall were segmented semi-automatically [3].

![Airway contours and masks](figures/segmentation.png)

*Airway contours and binary airway masks. At 0.55T, the masks match the Cartesian reference up to the longest readout (8.89 ms). At 3T, the boundaries blur and the contours leak into tissue at longer readouts (red arrows).*

### 2. "supercalifragilisticexpialidocious" (0.55T)

**Reconstruction.** Constrained reconstruction with temporal TV (λ_temporal = 0.1) at 1, 3 and 5 arms per frame, and at full sampling. Run `Code/PICS_Non_Cartesian.m` and set the number of arms per frame 
(`narms_frame`: 1, 3, 5, or 11 for full sampling) and `lambda_temporal = 0.1`.

## Requirements

- MATLAB R2024b
- [BART](https://mrirecon.github.io/bart/) (Berkeley Advanced Reconstruction Toolbox)
- Helper functions: `get_bart_path`, `wslPathCorrection`, `ismrm_estimate_csm_walsh`

## Citation

If you use this code or data, please cite [1] and [2].

## References

[1] S. Ramtilak, U. Goerke, S.B. Fain, S. Priya, D. Meyer, J.H. Holmes, S.G. Lingala, "Long-readout spiral dynamic speech MRI on a commercial 0.55 T scanner with standard gradients: exploiting reduced air–tissue off-resonance", Magnetic Resonance in Medicine (in preparation).

[2] S. Ramtilak, U. Goerke, S.B. Fain, S. Priya, D. Meyer, J.H. Holmes, S.G. Lingala, "Long-readout spiral dynamic speech MRI on a commercial 0.55 T scanner with standard gradients: exploiting reduced air–tissue off-resonance", Figshare, Dataset, 2026. https://doi.org/10.6084/m9.figshare.35297578.v1

[3] J. Kim, N. Kumar, S. Lee, S. Narayanan, "Enhanced airway-tissue boundary segmentation for real-time magnetic resonance imaging data", Proceedings of the 10th International Seminar on Speech Production (ISSP), Cologne, Germany, 2014.
