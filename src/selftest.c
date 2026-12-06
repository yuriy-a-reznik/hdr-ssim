/*!
 *  \file       selftest.c
 *  \brief      Numerical checks of the formulas of the paper and of their implementation in HDR-SSIM.
 *
 *  \details
 *  The formulas under test are those of the paper
 *
 *      Y. A. Reznik, "The Hidden Gamma in SSIM: Contrasts and Contrast Thresholds behind a Pixel-Value
 *      Metric", IS&T Electronic Imaging, 2027.
 *
 *  The program needs no data. It checks five statements of the paper:
 *
 *      1. Table 1: the closed forms of the point gamma agree with numerical derivatives of the transfer
 *         characteristics
 *      2. Section 4: the contrast thresholds that the original constant K2 sets at 100 cd/m^2 on five
 *         displays
 *      3. Section 4: the constants for a display are the original ones on the reference display, and they
 *         have the quoted values on an SDR display with a black level and under PQ
 *      4. Section 4: the closed form of the constants for SDR displays, formulas (20) to (22), agrees with
 *         the general formulas (17) and (18)
 *      5. Section 4: for SDR displays, SSIM with the constants for the display equals SSIM with the
 *         original constants on the reference display, for the same luminances
 *
 *  The program prints a heading for each statement and one line for each check. A line has the measured
 *  value and the bound that the value must not exceed. The program exits with status 0 if all checks pass
 *  and with status 1 otherwise.
 *
 *  \version    1.0
 *  \date       December 2026
 *  \author     Yuriy A. Reznik <yreznik@mit.edu>
 *  \copyright  (C) 2026 Yuriy A. Reznik.
 *  \license    MIT License (see the LICENSE file).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "hdrssim.h"

/* ********************************************************************************************** */
/*  Constants and state                                                                           */
/* ********************************************************************************************** */

/*! \brief Width of the test images, in pixels. */
#define W 64
/*! \brief Height of the test images, in pixels. */
#define H 64
/*! \brief Number of pixels of a test image. */
#define N (W * H)
/*! \brief The number pi. */
#define PI 3.14159265358979323846

/*! \brief Number of checks that have failed. */
static int failures = 0;

/* ********************************************************************************************** */
/*  Helpers                                                                                       */
/* ********************************************************************************************** */

/*!
 *  \brief Report one check: print its name, a measured value and the bound that the value must not exceed.
 *
 *  \param[in]  name   Name of the check.
 *  \param[in]  value  Measured value.
 *  \param[in]  bound  Largest value that passes.
 */
static void check(const char *name, double value, double bound)
{
    int ok;
    ok = value <= bound;
    printf("  %-74s %9.2e  (bound %.0e)  %s\n", name, value, bound, ok ? "ok" : "FAIL");
    if (!ok)
        failures++;
}

/*! \brief State of the linear congruential generator lcg(). */
static unsigned long lcg_state = 1UL;

/*!
 *  \brief Draw a uniform number in [0, 1) from a linear congruential generator.
 *
 *  \details
 *  The generator gives the same numbers on every platform.
 *
 *  \return The number.
 */
static double lcg(void)
{
    lcg_state = (lcg_state * 1103515245UL + 12345UL) & 0x7fffffffUL;
    return (double)lcg_state / 2147483648.0;
}

/*!
 *  \brief Fill an image with a texture of zero mean and unit RMS.
 *
 *  \details
 *  The texture is a sum of eight cosines of random frequency, direction and phase.
 *
 *  \param[out] t     Image: W * H values.
 *  \param[in]  fmax  Largest spatial frequency, in cycles per pixel.
 */
static void texture(double *t, double fmax)
{
    double fx[8], fy[8], ph[8], f, th, mean, rms;
    int i, k, x, y;
    for (k = 0; k < 8; k++) {
        f = fmax * (0.2 + 0.8 * lcg());
        th = PI * lcg();
        fx[k] = f * cos(th);
        fy[k] = f * sin(th);
        ph[k] = 2.0 * PI * lcg();
    }
    mean = 0.0;
    for (y = 0; y < H; y++) {
        for (x = 0; x < W; x++) {
            i = y * W + x;
            t[i] = 0.0;
            for (k = 0; k < 8; k++)
                t[i] += cos(2.0 * PI * (fx[k] * x + fy[k] * y) + ph[k]);
            mean += t[i];
        }
    }
    mean /= N;
    rms = 0.0;
    for (i = 0; i < N; i++) {
        t[i] -= mean;
        rms += t[i] * t[i];
    }
    rms = sqrt(rms / N);
    for (i = 0; i < N; i++)
        t[i] /= rms;
}

/*!
 *  \brief Estimate the point gamma by a central difference of ln f against ln V.
 *
 *  \param[in]  d  Display.
 *  \param[in]  v  Normalised pixel value.
 *  \return The estimate of the point gamma at v.
 */
static double numeric_gamma(const hdrssim_display *d, double v)
{
    double h;
    h = 1e-6;
    return (log(hdrssim_eotf(d, v * exp(h))) - log(hdrssim_eotf(d, v * exp(-h)))) / (2.0 * h);
}

/*!
 *  \brief Compute the contrast threshold that the original constant K2 sets at a luminance on a display.
 *
 *  \details
 *  Evaluates formula (9) of the paper for normalised pixel values, c_t = gamma(v) K2 / v, at the pixel
 *  value v of the luminance.
 *
 *  \param[in]  d  Display.
 *  \param[in]  l  Mean luminance in cd/m^2.
 *  \return The contrast threshold, in units of RMS contrast.
 */
static double threshold(const hdrssim_display *d, double l)
{
    double v;
    v = hdrssim_eotf_inverse(d, l);
    return hdrssim_point_gamma(d, v) * HDRSSIM_K2 / v;
}

/*!
 *  \brief Compute the constants for a display from the general formulas (16) to (18) of the paper.
 *
 *  \details
 *  Follows steps 2 to 4 of the procedure of Section 4: the mean luminance and the point gamma of the
 *  display, the targets, and the constants. For an SDR display with the gamma of the reference display,
 *  hdrssim_constants() evaluates the closed form of these formulas instead.
 *
 *  \param[in]  d   Display.
 *  \param[in]  v   Normalised mean pixel value of the patch, above 0.
 *  \param[out] c1  Constant C1, by formula (18).
 *  \param[out] c2  Constant C2, by formula (17).
 */
static void general_constants(const hdrssim_display *d, double v, double *c1, double *c2)
{
    double l, g, t, q;
    l = hdrssim_eotf(d, v);                     /* mean luminance */
    g = hdrssim_point_gamma(d, v);              /* point gamma */
    if (l > HDRSSIM_L_REF)
        l = HDRSSIM_L_REF;                      /* the target keeps its value above the reference white */
    t = HDRSSIM_GAMMA_REF * pow(HDRSSIM_L_REF / l, 1.0 / HDRSSIM_GAMMA_REF) * (v / g);
    q = HDRSSIM_GAMMA_REF / g;
    q = q * q - 1.0;
    if (q < 0.0)
        q = 0.0;
    *c2 = (HDRSSIM_K2 * t) * (HDRSSIM_K2 * t);
    *c1 = (HDRSSIM_K1 * t) * (HDRSSIM_K1 * t) + 2.0 * v * v * q;
}

/* ********************************************************************************************** */
/*  Main program                                                                                  */
/* ********************************************************************************************** */

/*!
 *  \brief Run all checks and report the result.
 *
 *  \return 0 if all checks pass, 1 otherwise.
 */
int main(void)
{
    static double ta[N], tb[N], va[N], vb[N], ra[N], rb[N];
    hdrssim_display disp[7], ref, d;
    const char *names[7];
    char label[128];
    double v, e, worst, c1, c2, k1, k2, s1, s2;
    double sdr_peak[5], sdr_black[5], lum[3];
    int i, j, k, m;

    names[0] = "SDR, peak 100, black 0, gamma 2.2 (the reference display)";
    hdrssim_set_sdr(&disp[0], 100.0, 0.0, 2.2);
    names[1] = "SDR, peak 100, black 0.5, gamma 2.2";
    hdrssim_set_sdr(&disp[1], 100.0, 0.5, 2.2);
    names[2] = "SDR, peak 1000, black 0.05, gamma 2.4";
    hdrssim_set_sdr(&disp[2], 1000.0, 0.05, 2.4);
    names[3] = "PQ";
    hdrssim_set_pq(&disp[3]);
    names[4] = "HLG, peak 1000, black 0";
    hdrssim_set_hlg(&disp[4], 1000.0, 0.0);
    names[5] = "HLG, peak 1000, black 0.05";
    hdrssim_set_hlg(&disp[5], 1000.0, 0.05);
    names[6] = "HLG, peak 4000, black 0.01";
    hdrssim_set_hlg(&disp[6], 4000.0, 0.01);
    hdrssim_set_sdr(&ref, HDRSSIM_L_REF, 0.0, HDRSSIM_GAMMA_REF);

    printf("1. point gamma, closed form of Table 1 against numerical derivative: max relative error\n");
    for (i = 0; i < 7; i++) {
        worst = 0.0;
        for (k = 2; k <= 98; k++) {
            v = 0.01 * k;
            /* skip the knee of HLG: the point gamma has a corner there, which the difference smooths */
            if (disp[i].type == HDRSSIM_HLG && fabs((1.0 - disp[i].lift) * v + disp[i].lift - 0.5) < 1e-3)
                continue;
            e = fabs(hdrssim_point_gamma(&disp[i], v) / numeric_gamma(&disp[i], v) - 1.0);
            if (e > worst)
                worst = e;
        }
        check(names[i], worst, 1e-5);
    }

    printf("2. contrast threshold with the original constant K2 = 0.03 at 100 cd/m^2 (Section 4 of the paper)\n");
    check("reference display: |c_t - 0.066|", fabs(threshold(&ref, 100.0) - 0.066), 1e-12);
    check("SDR, peak 100, black 0.5: |c_t - 0.060|", fabs(threshold(&disp[1], 100.0) - 0.060), 5e-4);
    hdrssim_set_sdr(&d, 1000.0, 0.0, 2.2);
    check("SDR, peak 1000, black 0: |c_t - 0.19|", fabs(threshold(&d, 100.0) - 0.19), 5e-3);
    check("HLG, peak 1000: |c_t - 0.17|", fabs(threshold(&disp[4], 100.0) - 0.17), 5e-3);
    check("PQ: |c_t - 0.30|", fabs(threshold(&disp[3], 100.0) - 0.30), 5e-3);

    printf("3. constants for a display, with K2' the constant K2 that sets the target (Section 4 of the paper)\n");
    worst = 0.0;
    for (k = 1; k <= 100; k++) {
        hdrssim_constants(&ref, 0.01 * k, &c1, &c2);
        e = fabs(sqrt(c2) / HDRSSIM_K2 - 1.0) + fabs(sqrt(c1) / HDRSSIM_K1 - 1.0);
        if (e > worst)
            worst = e;
    }
    check("reference display: relative difference from the original constants", worst, 1e-10);
    hdrssim_constants(&disp[1], 0.5, &c1, &c2);
    check("SDR, peak 100, black 0.5: |C2 / K2^2 - 1.21|", fabs(c2 / (HDRSSIM_K2 * HDRSSIM_K2) - 1.21), 5e-3);
    /* for normalised pixel values the constant K2' is the square root of the constant C2 */
    lum[0] = 100.0;
    lum[1] = 1000.0;
    lum[2] = 10000.0;
    worst = 0.0;
    for (j = 0; j < 3; j++) {
        hdrssim_constants(&disp[3], hdrssim_eotf_inverse(&disp[3], lum[j]), &c1, &c2);
        e = fabs(sqrt(c2) - 0.007);
        if (e > worst)
            worst = e;
    }
    check("PQ, 100 to 10000 cd/m^2: |K2' - 0.007|", worst, 5e-4);
    hdrssim_constants(&disp[3], hdrssim_eotf_inverse(&disp[3], 10.0), &c1, &c2);
    check("PQ, 10 cd/m^2: |K2' - 0.015|", fabs(sqrt(c2) - 0.015), 5e-4);
    hdrssim_constants(&disp[3], hdrssim_eotf_inverse(&disp[3], 1.0), &c1, &c2);
    check("PQ, 1 cd/m^2: |K2' - 0.027|", fabs(sqrt(c2) - 0.027), 5e-4);

    printf("4. closed form of the constants for SDR displays against the general formulas: max relative difference\n");
    sdr_peak[0] = 100.0;
    sdr_black[0] = 0.0;
    sdr_peak[1] = 100.0;
    sdr_black[1] = 0.1;
    sdr_peak[2] = 100.0;
    sdr_black[2] = 0.5;
    sdr_peak[3] = 300.0;
    sdr_black[3] = 0.3;
    sdr_peak[4] = 1000.0;
    sdr_black[4] = 0.05;
    for (i = 0; i < 5; i++) {
        hdrssim_set_sdr(&d, sdr_peak[i], sdr_black[i], HDRSSIM_GAMMA_REF);
        worst = 0.0;
        for (k = 1; k <= 100; k++) {
            v = 0.01 * k;
            general_constants(&d, v, &c1, &c2);         /* formulas (16) to (18) */
            hdrssim_constants(&d, v, &k1, &k2);         /* their closed form, formulas (20) to (22) */
            e = fabs(k1 / c1 - 1.0) + fabs(k2 / c2 - 1.0);
            if (e > worst)
                worst = e;
        }
        sprintf(label, "SDR, peak %g, black %g, gamma 2.2", sdr_peak[i], sdr_black[i]);
        check(label, worst, 1e-10);
    }

    printf("5. SDR displays: |SSIM for the display - SSIM for the reference display at the same luminances|\n");
    for (i = 0; i < 5; i++) {
        hdrssim_set_sdr(&d, sdr_peak[i], sdr_black[i], HDRSSIM_GAMMA_REF);
        worst = 0.0;
        for (m = 0; m < 4; m++) {
            /* A reference image va and a distorted image vb, as pixel values of the display d, and the
               pixel values ra and rb that have the same luminances on the reference display. The four
               pairs of images go from dark to bright. */
            texture(ta, 0.08);
            texture(tb, 0.30);
            for (k = 0; k < N; k++) {
                va[k] = 0.25 + 0.2 * m + 0.3 * ta[k];
                vb[k] = va[k] + 0.04 * tb[k] + 0.02 * (m - 1.5);
                va[k] = va[k] < 0.0 ? 0.0 : (va[k] > 1.0 ? 1.0 : va[k]);
                vb[k] = vb[k] < 0.0 ? 0.0 : (vb[k] > 1.0 ? 1.0 : vb[k]);
                ra[k] = hdrssim_eotf_inverse(&ref, hdrssim_eotf(&d, va[k]));
                rb[k] = hdrssim_eotf_inverse(&ref, hdrssim_eotf(&d, vb[k]));
            }
            if (hdrssim_ssim(va, vb, W, H, &d, &s1, NULL) != 0 || hdrssim_ssim(ra, rb, W, H, &ref, &s2, NULL) != 0)
                worst = 1.0;
            else if (fabs(s1 - s2) > worst)
                worst = fabs(s1 - s2);
        }
        sprintf(label, "SDR, peak %g, black %g, gamma 2.2", sdr_peak[i], sdr_black[i]);
        check(label, worst, 1e-9);
    }

    if (failures == 0) {
        printf("all checks passed\n");
        return 0;
    }
    printf("%d check(s) FAILED\n", failures);
    return 1;
}
