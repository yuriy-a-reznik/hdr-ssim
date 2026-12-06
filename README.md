# HDR-SSIM — Display-aware SSIM for SDR, PQ and HLG

Reference implementation accompanying the paper

> Y. A. Reznik, *The Hidden Gamma in SSIM: Contrasts and Contrast Thresholds
> behind a Pixel-Value Metric*, IS&T Electronic Imaging, 2027.

SSIM is computed on pixel values, and its two constants were chosen for
SDR images. The paper shows that the constants set contrast thresholds,
and that the same constants set different thresholds on different
displays. It gives the constants that set the same thresholds on every
display: those that the original constants set on an SDR display with
white at 100 cd/m². This package computes these constants, and SSIM with
them, for SDR displays, for the SMPTE ST 2084 quantizer (PQ) and for
hybrid log-gamma (HLG). It is in C89 and needs only libm.

## The formulas

SSIM compares a reference image `a` with a distorted image `b` under an
11 x 11 Gaussian window. With the means `mu_a` and `mu_b`, the variances
`s_aa` and `s_bb` and the covariance `s_ab` of the pixel values under
the window, it is

    SSIM = (2 mu_a mu_b + C1) / (mu_a^2 + mu_b^2 + C1) * (2 s_ab + C2) / (s_aa + s_bb + C2),

averaged over all positions of the window. The original constants are
`C1 = (K1 Vw)^2` and `C2 = (K2 Vw)^2`, with `K1 = 0.01`, `K2 = 0.03` and
`Vw` the pixel value of white.

A display has the transfer characteristic `L = f(V)`, which maps a pixel
value `V` to a luminance `L`. Its point gamma is
`gamma(V) = V f'(V) / f(V)`. The reference display is an SDR display
with the gamma `gref = 2.2`, white at `Lref = 100` cd/m² and no black
level. The constants for a display are set at every position of the
window, from the mean pixel value `V = (mu_a + mu_b) / 2` and its
luminance `L = f(V)`:

    ck*(L) = gref Kk (Lref / min(L, Lref))^(1/gref),                       k = 1, 2
    C2     = [c2*(L) V / gamma(V)]^2
    C1     = [c1*(L) V / gamma(V)]^2 + 2 V^2 max{(gref / gamma(V))^2 - 1, 0}

The target `ck*(L)` is the threshold that the constant `Kk` sets on the
reference display. Above the white of the reference display it keeps
its value at `Lref`.

For an SDR display with the gamma `gref`, the peak luminance `Lw` and
the black level `Lb`, the constants have a closed form. With
`v = V / Vw`,

    C2    = K2^2 Vw^2 max(v + v0, kappa)^2
    C1    = K1^2 Vw^2 max(v + v0, kappa)^2 + 2 Vw^2 v0 (2 v + v0)
    v0    = rho / (1 - rho),    rho = (Lb / Lw)^(1/gref)
    kappa = (1 + v0) (Lref / Lw)^(1/gref)

With these constants SSIM gives the same score as SSIM with the original
constants on the reference display, for the same luminances up to
`Lref`.

For content given as luminance, the luminance is encoded for the
reference display, `v = (L / Lref)^(1/gref)`, and the constants are
`Ck = Kk^2 max(1, v)^2`.

The transfer characteristics and the point gammas of SDR displays, PQ
and HLG are in Table 1 of the paper and in `src/hdrssim.c`.

## Build

    make            # builds hdrssim, hdrssim_test and table2
    make test       # runs the self-test
    make table      # prints Table 2 of the paper

On Windows, open `build/hdr-ssim.sln` in Visual Studio.

## Use

    ./hdrssim -d pq reference.y4m distorted.y4m              # HDR video in PQ
    ./hdrssim -d hlg -p 1000 reference.y4m distorted.y4m     # HLG video, peak 1000 cd/m²
    ./hdrssim -p 300 -b 0.3 reference.pgm distorted.pgm      # SDR image, peak 300 and black level 0.3 cd/m²
    ./hdrssim reference.pfm distorted.pfm                    # two images given as luminance in cd/m²

`./hdrssim -h` lists the file formats and the options. For every frame
the tool prints SSIM with the constants for the display and SSIM with
the original constants. For luminance without a display it prints one
score.

The library is `src/hdrssim.c`, with its interface in `src/hdrssim.h`.
Each function is documented with its implementation. The library takes
normalised pixel values, with 0 for black and 1 for white. The tool maps
the code values of a file to this scale, in the full or the narrow
range. The metric is computed on one plane: the luma of a video or a
grey image. The window is evaluated at every pixel, with the images
extended by reflection at the borders.

## Table 2 of the paper

`make table` prints Table 2 of the paper and the numbers quoted with it.
The program `table2` reads the SSIM scores of the 4159 distorted images
of the UPIQ data set (https://doi.org/10.17863/CAM.68372) from
`paper/upiq_sdr.txt` and `paper/upiq_hdr.txt`. The scores of the HDR
images are computed on floating-point PQ and HLG values, and the scores
of the SDR images on the luma of the 8-bit images. All scores were
computed with a Python implementation of the same formulas, which is in
the history of this repository.

From the luminance of the two images in PFM files, the tool reproduces
the first five scores of `upiq_hdr.txt` to within 1e-8: with `-d pq`,
with `-d hlg -p 4000` and with no option. The luminance is
`0.2126 R + 0.7152 G + 0.0722 B` of the EXR images of UPIQ.

## License

MIT. See `LICENSE`.
