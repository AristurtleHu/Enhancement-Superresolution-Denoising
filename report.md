---
title: "EE180 Fall Homework 2"
subtitle: "Gray-Level Enhancement, Interpolation and Blending, and Thyroid Ultrasound Denoising"
author: "Renyi Yang (ID: 2023533030)"
date: "Due: November 18, 23:59"
fontsize: 10pt
geometry: margin=2.2cm
papersize: a4
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

# 1. Gray-Level Image Enhancement

## 1.1 Data and methods

The supplied image `data/q1/moon_development.png` is an 8-bit grayscale image
($512\times512$, values 25--139, mean 74.98). It was converted to floating point
by $r = I_{8}/255$ and all transforms were applied in $[0,1]$. The following
seven images were evaluated (the original plus six enhancements):

* **Gamma transformation:** $s = r^{\gamma}$ with $\gamma\in\{0.4,0.7,1.4\}$.
* **Percentile contrast stretch:** $s = \operatorname{clip}\big((r-P_{lo})/(P_{hi}-P_{lo}),0,1\big)$
  with $(P_{lo},P_{hi})=(P_1,P_{99})$ and $(P_5,P_{95})$. For this image the
  bounds are $(51,88)/255$ and $(68,80)/255$, respectively.
* **Global histogram equalization (HE):** the 256-bin CDF of the 8-bit image is
  used as a lookup table, with the minimum nonzero CDF value removed and the
  result normalized to $[0,1]$ before quantizing back to 8-bit.

For every result the 8-bit image was formed by rounding and clipping,
$Q=\operatorname{round}(255s)$. The 256-bin histogram $p(g)$ of $Q$ was then
used to compute the protocol statistics: mean, population RMS contrast
(standard deviation), central span $P_{90}-P_{10}$, fraction of pixels at 0 or
255, number of occupied levels, and entropy $-\sum_g p(g)\log_2 p(g)$.
Mean, RMS contrast, and span are reported in $[0,1]$ after dividing $Q$ by 255;
the other three quantities are dimensionless.

## 1.2 Quantitative results

Table 1. Q1 statistics computed from the 256-bin histograms of the 8-bit
results. Mean, RMS, and span are in $[0,1]$; saturation is the fraction of
pixels at 0 or 255.

| Method | Mean | RMS contrast | $P_{90}-P_{10}$ | Saturation | Levels | Entropy |
|:-----------------------|------:|------:|------:|------:|------:|------:|
| Original | 0.2940 | 0.0236 | 0.0275 | 0.00% | 109 | 3.7587 |
| Gamma 0.4 | 0.6121 | 0.0216 | 0.0235 | 0.00% | 91 | 3.4740 |
| Gamma 0.7 | 0.4232 | 0.0246 | 0.0275 | 0.00% | 105 | 3.7578 |
| Gamma 1.4 | 0.1806 | 0.0196 | 0.0235 | 0.00% | 93 | 3.5305 |
| Stretch P1--P99 | 0.6483 | 0.1229 | 0.1882 | 2.11% | 38 | 3.6611 |
| Stretch P5--P95 | 0.6027 | 0.2360 | 0.5843 | 10.71% | 13 | 3.3223 |
| Histogram equalization | 0.5542 | 0.2878 | 0.8196 | 0.49% | 32 | 3.6628 |

The input is strongly compressed: its central 80% spans only 0.0275 (about
seven 8-bit levels) and its entropy is 3.76 bit. Gamma transformations are
monotonic and introduce no saturation, but they do not expand the central
span: gamma 0.4 brightens the image to a mean of 0.612 while slightly reducing
RMS contrast and entropy, and gamma 0.7 changes the mean to 0.423 while leaving
the span and entropy almost unchanged. Gamma 1.4 darkens the already dark
image.

The two stretches act very differently. The P1--P99 stretch expands the bulk
of the histogram by a factor of about seven in span and five in RMS contrast,
while clipping only the extreme 1% tails at each end (2.11% total saturation).
Because the input contains only 38 distinct levels inside $[P_1,P_{99}]$, the
output histogram is a comb of 38 spikes (Fig. 2), so the stretch is effectively
a one-to-one expansion of those levels with gaps between them; the remaining
71 input levels are the clipped tails. The P5--P95 stretch maps only 13 input
levels to the full range and clips 10.71% of the pixels, which produces visible
posterization. HE gives the largest RMS contrast (0.288) and span (0.820) with
only 0.49% saturation, but its output occupies just 32 levels with large gaps
between them and a strongly redistributed midtone distribution (Fig. 2).

![Original image and the six enhanced images, all displayed with the
same range $[0,1]$.](image/q1_comparison.png){width=6.3in}

![256-bin histograms of the 8-bit results on common axes. The
probability axis is logarithmic and the limits are identical in all
panels.](image/q1_histograms.png){width=6.3in}

## 1.3 Visual comparison of representative regions

Figure 3 shows matched $128\times128$ crops of the crater at upper left
(rows 75--202, columns 85--212) and of the textured highland/terminator area
near the bottom center (rows 340--467, columns 175--302). The original and the
gamma images retain the low-contrast appearance of the input; gamma 0.4 raises
the background level but compresses the small-scale contrast. The P1--P99
stretch makes small craters, rays, and terrain boundaries clearly visible; the
cost is that the brightest crater rims and darkest shadows reach 0 or 255 and
the fine speckle-like texture is strongly amplified. The P5--P95 stretch and
HE amplify the same texture even more and show coarse quantization steps.

![Matched $128\times128$ crops of two representative regions for all
seven images, with the same display range.](image/q1_details.png){width=6.3in}

## 1.4 Selected method and discussion

**Selected method: percentile stretch with bounds $(P_1,P_{99})$.** It is the
best compromise among the tested global transforms for the stated objective.
It increases the central span from 0.0275 to 0.1882 and the RMS contrast from
0.0236 to 0.1229, so low-contrast terrain and small impact structures that are
invisible in the original become visible in Fig. 3. It clips only the 1% tails
(2.11% total saturation), keeps entropy at 3.66 bit (close to the input value
of 3.76 bit), and does not redistribute the histogram as aggressively as HE.
The P5--P95 stretch was rejected because it clips 10.71% of the pixels and
leaves only 13 levels, and HE was rejected because it produces a gappy
32-level histogram with harsh texture amplification even though its nominal
saturation is low. The gamma transforms were rejected for this objective because
they preserve the input's narrow contrast; gamma 0.7 is the conservative
alternative when photometric fidelity is more important than detail
visibility.

The main advantages of the P1--P99 stretch are its simplicity, its
parameter-free monotonic mapping inside the selected range, and its strong
increase in local visibility without affecting spatial resolution. Its
limitations are equally clear. It is a global, non-adaptive operation: a single
pair of percentiles must serve dark maria and bright highlands, and different
lunar regions would need different bounds. It deliberately discards the two
tails, amplifies high-frequency noise together with real texture, and, because
the input has only 38 levels in the retained range, the 8-bit output has a
comb-like histogram with visible gaps (potential banding). The transform also
raises the mean to 0.648 because the bulk of the input lies above the midpoint
of $[P_1,P_{99}]$; this is an expected global brightness shift, not a
photometric calibration. For quantitative
photometry or when noise amplification is unacceptable, gamma 0.7 is safer;
an adaptive local method (for example CLAHE) would be the natural extension,
but it is outside the requested set of global transforms.

# 2. Image Interpolation and Blending

## 2.1 Interpolation and blending

The $128\times128$ observation was mapped to $512\times512$ using the specified
zero-based coordinate mapping
\begin{equation}
u = \frac{x+0.5}{4}-0.5,
\end{equation}
with edge replication outside the source domain. Nearest-neighbor (NN) selects
the source pixel nearest to $u$, i.e. index
$\operatorname{clip}(\lfloor u+0.5\rfloor,0,127)$. Bilinear interpolation (BL)
uses the two neighboring source indices in each direction,
$i_0=\lfloor u\rfloor$ and $i_1=i_0+1$, both clipped to $[0,127]$, with weights
$1-w$ and $w=u-\lfloor u\rfloor$. All calculations used floating-point RGB
values in $[0,1]$ without intermediate quantization.

The five blends are
\begin{equation}
I_{\alpha} = \alpha I_{NN} + (1-\alpha) I_{BL},
\qquad \alpha\in\{0,0.25,0.50,0.75,1\},
\end{equation}
so $\alpha=0$ is pure bilinear and $\alpha=1$ is pure nearest-neighbor. The
implementation was checked on a constant image, on a linear ramp (bilinear
reproduces the ramp exactly under the specified mapping), and by verifying
that $\alpha=1$ reproduces $I_{NN}$ exactly.

## 2.2 Derivation of the optimal blend

Let $e_{NN}=I_{NN}-R$ and $e_{BL}=I_{BL}-R$, and define
\begin{equation}
A=\operatorname{mean}(e_{NN}^2),\qquad
B=\operatorname{mean}(e_{BL}^2),\qquad
C=\operatorname{mean}(e_{NN}e_{BL}),
\end{equation}
where the mean is over all pixels and channels. Since
$e_{\alpha}=\alpha e_{NN}+(1-\alpha)e_{BL}$,
\begin{equation}
\operatorname{MSE}(\alpha)
= \alpha^2 A + (1-\alpha)^2 B + 2\alpha(1-\alpha)C.
\end{equation}
Differentiating,
\begin{equation}
\frac{d}{d\alpha}\operatorname{MSE}
= 2\big[\alpha(A+B-2C)-(B-C)\big],
\qquad
\frac{d^2}{d\alpha^2}\operatorname{MSE}=2(A+B-2C)\ge 0,
\end{equation}
because $A+B-2C=\operatorname{mean}((e_{NN}-e_{BL})^2)\ge0$. The stationary
point is therefore a minimum (unless the two interpolators are identical):
\begin{equation}
\alpha^{*}=\frac{B-C}{A+B-2C},
\qquad
\operatorname{MSE}(\alpha^{*})=\frac{AB-C^{2}}{A+B-2C}.
\end{equation}
The endpoints are $\operatorname{MSE}(0)=B$ and $\operatorname{MSE}(1)=A$. The
constrained optimum lies strictly inside $(0,1)$ when $0<B-C<A+B-2C$, i.e.
\begin{equation}
C<\min(A,B).
\end{equation}
This is the condition for an intermediate blend to beat **both** endpoints. In
terms of the error correlation
$\rho=C/\sqrt{AB}$, and assuming $A>B$, it reads
$\rho<\sqrt{B/A}$: the errors may be positively correlated, but not so
strongly that the better interpolator cannot be improved by a small admixture
of the other.

## 2.3 Results

For the given pair, $A=0.00474777$, $B=0.00335145$, and $C=0.00310771$. Thus
$C<\min(A,B)=0.00335145$ holds, and
\begin{equation}
\alpha^{*}=\frac{0.00335145-0.00310771}{0.00474777+0.00335145-2(0.00310771)}
=0.1294 .
\end{equation}
The corresponding minimum is $\operatorname{MSE}(\alpha^{*})=0.00331992$. Table
2 lists the measured MSE and PSNR of both endpoints, all sampled blends, and
the continuous optimum; the quadratic formula reproduces every measured value
to better than $10^{-15}$.

Table 2. Q2 reconstruction error for the two endpoints, the five sampled
blends, and the continuous optimum. PSNR uses a peak value of 1.

| $\alpha$ | Interpretation | MSE | PSNR (dB) |
|:---:|:---|---:|---:|
| 0.00 | pure bilinear | 0.00335145 | 24.7477 |
| 0.25 | sampled blend | 0.00334732 | 24.7530 |
| 0.50 | sampled blend | 0.00357866 | 24.4628 |
| 0.75 | sampled blend | 0.00404548 | 23.9303 |
| 1.00 | pure nearest neighbor | 0.00474777 | 23.2351 |
| 0.1294 | continuous optimum | 0.00331992 | 24.7887 |

![Reference, $128\times128$ observation, and the five blends. All
panels use the same display range and the same physical
size.](image/q2_comparison.png){width=6.3in}

![MSE versus the blending weight. The curve is the quadratic
prediction, the dots are the sampled blends, and the star is the continuous
optimum.](image/q2_mse.png){width=5.2in}

## 2.4 Verification and discussion

The predicted optimum is a shallow interior minimum at $\alpha^{*}=0.129$,
close to the bilinear endpoint. Its MSE is $0.00331992$, which is $0.94\%$
below the bilinear endpoint and $0.82\%$ below the best sampled blend
($\alpha=0.25$, MSE $0.00334732$); it is $30.1\%$ below the nearest-neighbor
endpoint. The sampled blend at $\alpha=0.25$ is already very close to the
optimum, while $\alpha=0.5$ and $\alpha=0.75$ are worse than pure bilinear
because they add too much of the blocky nearest-neighbor reconstruction. The
experiment therefore confirms the predicted minimum: the measured curve is
quadratic, its minimum is at the predicted weight, and the predicted and
measured values agree to machine precision.

The condition $C<\min(A,B)$ is satisfied only narrowly: the error correlation
is $\rho=0.779$, while the threshold for this pair is $\sqrt{B/A}=0.840$. Both
interpolators share the same missing high-frequency content, so their errors
are positively correlated. Nearest-neighbor has the larger error
($A/B=1.42$), but a small amount of its step-like high-frequency content
partially compensates the over-smoothing of bilinear, which is why a small
$\alpha$ lowers the MSE. The gain is nevertheless negligible in practice
(0.94%, or 0.04 dB PSNR): the two reconstructions differ mainly in the
high-frequency band that the factor-four downsampling has already destroyed,
and no interpolation can restore it. Visually, the optimum is
indistinguishable from bilinear; the main visible difference is the blockiness
of the nearest-neighbor endpoint. The exercise shows that an intermediate
blend can outperform both endpoints mathematically, but only when the errors
are sufficiently decorrelated, and here the achievable gain is too small to
matter.

# 3. Thyroid Ultrasound Denoising

## 3.1 Data preparation

The supplied images and masks were already rotated 90 degrees clockwise. Each
pair was resized with preserved aspect ratio to fit a $256\times256$ canvas
and centered with zero padding. The image was converted to floating point in
$[0,1]$ and resized with bilinear interpolation without intermediate 8-bit
quantization; the mask used nearest-neighbor resizing and was kept binary. Table 3 gives the prepared sizes.

Table 3. Q3 preparation: original size, content size after aspect-preserving
resize, and zero padding on each side of the $256\times256$ canvas.

| Case | Original $(w\times h)$ | Resized content | Padding |
|:---|:---:|:---:|:---|
| case01 | $351\times283$ | $256\times206$ | 25 rows top and bottom |
| case02 | $217\times242$ | $230\times256$ | 13 columns left and right |
| case03 | $264\times225$ | $256\times218$ | 19 rows top and bottom |

The valid ultrasound field is $V=\{I>0\}$; padded pixels and black pixels
outside the field are excluded from all measurements. The gland mask $T$ is
used only to define evaluation regions.

## 3.2 Denoising methods and settings

* **Gaussian filter:** `scipy.ndimage.gaussian_filter` with
  $\sigma=0.75$ pixel, applied to the prepared image with nearest-edge padding.
* **Bilateral filter:** normalized bilateral filter with
  $\sigma_{spatial}=3$ pixels and $\sigma_{color}=0.03$ in $[0,1]$ intensity
  units. The window radius is $\lceil3\sigma_{spatial}\rceil=9$ pixels, and
  spatial and range weights are Gaussian; padding is edge replication. No
  quantization is used.
* **SRAD:** the supplied `codes/q3_srad.py` implementation with 10 iterations,
  $q_0=0.10$, time step $0.20$, and `valid`$=V$ so that pixels outside the
  ultrasound field are restored to zero after every update.

All filters were applied to the full prepared canvas; Gaussian and bilateral
filtering do not use the mask, and SRAD uses only $V$, not $T$.

## 3.3 Evaluation regions and metrics

The $15\times15$ ENL region is the unique range given in the protocol
(`case01` rows 108:123, columns 154:169; `case02` 77:92, 119:134; `case03`
98:113, 142:157, zero-based half-open). With $T$ the gland mask and
$d_T$ the Euclidean distance transform of $T$ (distance to the nearest
background pixel), the regions are
\begin{equation}
R_{in}=T\cap V\cap\{3\le d_T\le 8\},\qquad
R_{out}=\overline{T}\cap V\cap\{3\le d_{\overline{T}}\le 8\},
\end{equation}
and the boundary band is
\begin{equation}
B=\big(\operatorname{dilate}(T,\operatorname{disk}(2))\oplus
\operatorname{erode}(T,\operatorname{disk}(2))\big)\cap V .
\end{equation}
Population variances (division by the number of pixels) are used:
\begin{equation}
\operatorname{ENL}(I)=\frac{\operatorname{mean}_{R_{ENL}}(I)^2}
{\operatorname{var}_{R_{ENL}}(I)},\qquad
\operatorname{CNR}(I)=\frac{|\operatorname{mean}_{R_{in}}(I)-
\operatorname{mean}_{R_{out}}(I)|}
{\sqrt{\operatorname{var}_{R_{in}}(I)+\operatorname{var}_{R_{out}}(I)}}.
\end{equation}
The boundary similarity is the cosine similarity of the two Laplacian
vectors inside $B$:
\begin{equation}
\beta_B=\frac{\langle \nabla^2 I|_B,\nabla^2 I_f|_B\rangle}
{\|\nabla^2 I|_B\|\,\|\nabla^2 I_f|_B\|},
\end{equation}
where $\nabla^2$ is the four-neighbor Laplacian
$[[0,1,0],[1,-4,1],[0,1,0]]$ applied with reflect boundary handling; $\beta_B=1$
means identical boundary structure and lower values mean stronger boundary
change. The region sizes are $|R_{in}|=1459$--$2101$,
$|R_{out}|=1967$--$2445$, and $|B|=1331$--$1690$ pixels.

![Evaluation regions on the prepared canvas: red $R_{in}$, blue
$R_{out}$, green band $B$, yellow $R_{ENL}$.](image/q3_regions.png){width=6.3in}

## 3.4 Results

Table 4. Q3 measurements for every case and method. $\beta$ is relative to the
original image in the same case; for the original it is 1 by definition.

| Case | Method | ENL | CNR | $\beta_B$ |
|:---|:---|---:|---:|---:|
| case01 | Original | 243.75 | 0.7006 | 1.0000 |
| case01 | Gaussian | 330.39 | 0.7194 | 0.8816 |
| case01 | Bilateral | 356.65 | 0.7091 | 0.9701 |
| case01 | SRAD | 360.84 | 0.7086 | 0.9162 |
| case02 | Original | 221.78 | 0.5746 | 1.0000 |
| case02 | Gaussian | 576.37 | 0.6303 | 0.8716 |
| case02 | Bilateral | 675.20 | 0.5990 | 0.9678 |
| case02 | SRAD | 648.88 | 0.5912 | 0.9754 |
| case03 | Original | 154.03 | 0.8041 | 1.0000 |
| case03 | Gaussian | 279.98 | 0.8721 | 0.8606 |
| case03 | Bilateral | 377.16 | 0.8210 | 0.9750 |
| case03 | SRAD | 334.53 | 0.8300 | 0.9463 |

Table 5. Arithmetic mean over the three cases.

| Method | ENL | CNR | $\beta_B$ |
|:---|---:|---:|---:|
| Original | 206.52 | 0.6931 | 1.0000 |
| Gaussian | 395.58 | 0.7406 | 0.8713 |
| Bilateral | 469.67 | 0.7097 | 0.9710 |
| SRAD | 448.09 | 0.7100 | 0.9460 |

All three methods increase ENL in every case. Averaged over cases, ENL rises
from 206.5 to 395.6 (Gaussian, $+91.5\%$), 469.7 (bilateral, $+127.4\%$), and
448.1 (SRAD, $+117.0\%$). Bilateral has the highest mean ENL; SRAD is
marginally higher in case 01, while bilateral leads in cases 02 and 03. CNR
increases only modestly: from 0.693 to 0.741 (Gaussian, $+6.9\%$), 0.710
(bilateral, $+2.4\%$), and 0.710 (SRAD, $+2.4\%$). Boundary similarity
separates the methods more clearly: Gaussian drops to 0.871, SRAD to 0.946,
and bilateral to 0.971. Bilateral has the highest $\beta$ in cases 01 and 03;
in case 02 SRAD is marginally higher (0.975 vs 0.968). Gaussian always has the
lowest $\beta$.

The per-case spread is substantial. Case 02 has the lowest original CNR and the
largest ENL gains (Gaussian $+159.9\%$, bilateral $+204.4\%$, SRAD
$+192.6\%$), whereas case 03 has the highest original CNR and smaller relative
gains (Gaussian $+81.8\%$, bilateral $+144.9\%$, SRAD $+117.2\%$). The fixed
parameter set therefore does not produce the same balance on every image.

![case01: original, Gaussian, bilateral, and SRAD results with ENL,
CNR, and $\beta$ annotated.](image/q3_case01_comparison.png){width=6.3in}

![case02: original and denoised results.](image/q3_case02_comparison.png){width=6.3in}

![case03: original and denoised results.](image/q3_case03_comparison.png){width=6.3in}

![case01 left-lobe crops, rows 55:155 and columns 30:130 (top), and absolute
residual maps $|I-I_f|$ (bottom). The residual maps share one color scale
(0--0.076); Gaussian leaves strong residuals along the capsule and other
boundaries, bilateral leaves mostly fine speckle, and SRAD leaves an
intermediate pattern.](image/q3_case01_detail.png){width=6.3in}

## 3.5 Interpretation and applications

**Method assumptions.** The Gaussian filter assumes additive, stationary,
signal-independent noise and removes it with an isotropic low-pass filter; it
has no edge model, so it necessarily blurs boundaries and fine texture. The
bilateral filter assumes a piecewise-smooth signal in which pixels belonging
to the same structure have similar intensities; its range weight
($\sigma_{color}=0.03$) suppresses averaging across intensity steps larger
than about 3% of the full scale, so strong boundaries survive while
within-region speckle is averaged. Real ultrasound speckle is multiplicative
and spatially correlated, and fine texture can have the same local contrast as
noise, so the bilateral filter cannot distinguish texture from speckle. SRAD
models multiplicative speckle directly through the instantaneous coefficient
of variation $q$; diffusion is strong where $q$ is small (homogeneous speckle)
and weak where $q$ is large (edges). The fixed $q_0=0.10$ is the
noise/edge threshold, and 10 iterations is a moderate amount of diffusion. The
three methods therefore encode different assumptions, and the measurements
reflect those differences: Gaussian gains the most CNR but loses the most
boundary information, bilateral gains the most ENL while preserving boundaries,
and SRAD sits between them with a slightly stronger boundary change than
bilateral.

The residual maps in Fig. 10 make the distinction concrete. Gaussian residuals
are concentrated on the capsule, septa, and vessel walls, i.e. exactly where
the low-pass filter changes structure. Bilateral residuals are dominated by
low-amplitude speckle inside the tissue with much weaker edge residuals.
SRAD residuals lie between these extremes and are spread over textured tissue
as well as some boundaries, consistent with its lower $\beta$. CNR alone would
rank Gaussian first, but this is misleading: smoothing lowers the variances in
both regions and therefore raises the ratio even while the boundary is being
blurred. $\beta$ and the residual maps show the structural cost that CNR hides.

**Use 1: mean intensity in homogeneous tissue.** The relevant requirements are
a low variance and an unbiased local mean. ENL captures exactly this
trade-off, and all three methods improve it, with bilateral and SRAD giving
the largest gains. For a homogeneous ROI away from boundaries, any of the
three is adequate; bilateral and SRAD are preferable because they reduce
speckle without pulling in intensities from neighboring tissue, whereas
Gaussian blurs across boundaries if the ROI is close to one. The reported mean
is a display intensity in $[0,1]$, not a calibrated echo amplitude, and the
already high original ENL (154--244) suggests that these images have
been processed before delivery; absolute ENL values should not be compared with
raw speckle literature, only relative changes.

**Use 2: delineating a weak anatomical boundary.** This task needs edge
contrast and edge localization, not just region statistics. CNR suggests
Gaussian, but its $\beta=0.871$ and its edge residuals show that it broadens
and shifts boundaries, which is the opposite of what a weak boundary needs.
Bilateral has the best boundary preservation (mean $\beta=0.971$) and is the
best choice of the three, with SRAD a close second ($0.946$) when speckle is
strong. The bilateral range scale is a limitation: a boundary whose contrast
is below $\sigma_{color}$ will be treated as noise and smoothed, so
$\sigma_{color}$ must be set below the weakest boundary contrast of interest.
For the same reason, the fixed $q_0$ in SRAD assumes a particular edge/noise
separation and may need tuning on other images.

**Use 3: analyzing local tissue texture.** Texture analysis needs the
mid- and high-frequency patterns and the speckle statistics to be preserved,
not removed. All three filters remove some of this information, and a high ENL
is a sign that texture has been averaged away, not a sign of a good texture
preserving filter. Gaussian is the most destructive; bilateral preserves
some within-region structure but changes speckle statistics and can introduce
patchiness; SRAD smooths homogeneous regions and can erase low-contrast
texture. ENL and CNR are not texture-preservation metrics. For texture work,
the unfiltered image, or a much milder filter with parameters validated by a
texture-specific measure (for example GLCM statistics or the power spectrum),
would be more appropriate.

**Limits of the conclusions.** Only three cases, one fixed parameter set, and
one annotation per image were available, and no noise-free ground truth
exists. The metrics depend on the mask, the $15\times15$ ENL ROI, the 3--8
pixel bands, the Laplacian scale, and the resizing operation, all of which
change the noise correlation. The results support relative statements (for
example, bilateral preserves boundaries better than Gaussian on these three
cases), not clinical or general claims about thyroid ultrasound. A larger
study with several annotators, multiple parameter settings, and a
texture-specific evaluation would be needed before choosing a filter for a
clinical task.

# 4. Reproducibility

The implementation uses Python 3.14 with NumPy 2.5.3, SciPy 1.18.1,
Matplotlib 3.11.2, and Pillow; no other image-processing package is required.
The supplied `codes/q3_srad.py` is used unchanged. From the repository root:

```bash
python codes/q1_enhance.py    # writes image/q1_*.png and results/q1_metrics.json
python codes/q2_interp.py     # writes image/q2_*.png and results/q2_metrics.json
python codes/q3_denoise.py    # writes image/q3_*.png and results/q3_metrics.json
```

All paths are relative to the repository root. The scripts generate every
figure in this report and print the tables to standard output; the JSON files
contain the same numbers at full precision. The bilateral filter is
implemented directly (window radius 9, Gaussian spatial and range weights,
edge replication) so that its parameter convention is explicit. The Q1
histogram equalization uses the 256-bin CDF with the minimum nonzero CDF value
removed; the Q2 coordinate mapping, edge replication, and the Q3 Laplacian are
stated above.
