/*!
 *  \file       hdrssim.c
 *  \brief      Implementation of HDR-SSIM: displays, constants of SSIM for a display, and the metric.
 *
 *  \details
 *  This file implements the formulas of the paper
 *
 *      Y. A. Reznik, "The Hidden Gamma in SSIM: Contrasts and Contrast Thresholds behind a Pixel-Value
 *      Metric", IS&T Electronic Imaging, 2027.
 *
 *  SSIM compares a reference image a with a distorted image b one window at a time. With the means mu_a and
 *  mu_b, the variances s_aa and s_bb, and the covariance s_ab of the pixel values under the window, it is
 *
 *      SSIM = (2 mu_a mu_b + C1) / (mu_a^2 + mu_b^2 + C1) * (2 s_ab + C2) / (s_aa + s_bb + C2),
 *
 *  averaged over all positions of the window. The first ratio is the mean factor and the second ratio is
 *  the variance factor. The original constants are C1 = (K1 Vw)^2 and C2 = (K2 Vw)^2, with K1 = 0.01,
 *  K2 = 0.03 and Vw the pixel value of white.
 *
 *  A display is described by its transfer characteristic L = f(V), which maps a pixel value V to a
 *  luminance L. Its point gamma is the slope of the transfer characteristic on logarithmic axes,
 *  gamma(V) = V f'(V) / f(V). The reference display is an SDR display with the gamma gref = 2.2, white at
 *  Lref = 100 cd/m^2 and no black level.
 *
 *  The paper shows that the constants set contrast thresholds, and that these thresholds depend on the
 *  point gamma of the display. The constants for a display are chosen so that a patch has the contrast
 *  threshold that the original constants set on the reference display at the same mean luminance. On the
 *  reference display they are the original constants.
 *
 *  The functions of this file are:
 *
 *      displays     hdrssim_set_sdr          SDR display: a power law with a black level, as in BT.1886
 *                   hdrssim_set_pq           SMPTE ST 2084 quantizer (PQ)
 *                   hdrssim_set_hlg          hybrid log-gamma (HLG) of BT.2100
 *                   hdrssim_eotf             transfer characteristic (Table 1 of the paper)
 *                   hdrssim_eotf_inverse     its inverse
 *                   hdrssim_point_gamma      point gamma (Table 1 of the paper)
 *      constants    hdrssim_constants        C1 and C2 for a display (formulas (16) to (22) of the paper)
 *      metric       hdrssim_ssim             SSIM with the constants for a display
 *
 *  All pixel values in this file are normalised: the pixel value of black is 0 and the pixel value of white
 *  is Vw = 1. The caller maps the code values of an image to this scale, in the full or the narrow range.
 *  Luminances are in cd/m^2.
 *
 *  The code is ANSI C (C89). It needs only the standard C library and libm.
 *
 *  \version    1.0
 *  \date       December 2026
 *  \author     Yuriy A. Reznik <yreznik@mit.edu>
 *  \copyright  (C) 2026 Yuriy A. Reznik.
 *  \license    MIT License (see the LICENSE file).
 */

#include <math.h>
#include <stdlib.h>

#include "hdrssim.h"

/* ********************************************************************************************** */
/*  Constants of the implementation                                                               */
/* ********************************************************************************************** */

/*! \brief Radius of the window: the window has 2 * RADIUS + 1 = 11 taps in each direction. */
#define RADIUS 5
/*! \brief Number of taps of the window in each direction. */
#define TAPS (2 * RADIUS + 1)
/*! \brief Standard deviation of the Gaussian window, in pixels. */
#define SIGMA 1.5
/*! \brief Number of moments under the window kept for every pixel: two means and three second moments. */
#define MOMENTS 5

/*! \brief Smallest mean pixel value at which hdrssim_constants() evaluates its formulas. */
#define V_MIN 1e-6

/* Constants of the SMPTE ST 2084 quantizer: */
#define PQ_M1   (2610.0 / 16384.0)  /*!< Constant m1 of the standard.                                   */
#define PQ_M2   (2523.0 / 32.0)     /*!< Constant m2 of the standard.                                   */
#define PQ_P1   (3424.0 / 4096.0)   /*!< Constant c1 of the standard, p1 in the paper.                  */
#define PQ_P2   (2413.0 / 128.0)    /*!< Constant c2 of the standard, p2 in the paper.                  */
#define PQ_P3   (2392.0 / 128.0)    /*!< Constant c3 of the standard, p3 in the paper.                  */
#define PQ_PEAK 10000.0             /*!< Peak luminance of the quantizer, in cd/m^2.                    */

/* Constants of HLG (BT.2100-3, Table 5): */
#define HLG_H1 0.17883277                           /*!< Constant a of BT.2100, h1 in the paper.        */
#define HLG_H2 (1.0 - 4.0 * HLG_H1)                 /*!< Constant b of BT.2100, h2 in the paper.        */
#define HLG_H3 (0.5 - HLG_H1 * log(4.0 * HLG_H1))   /*!< Constant c of BT.2100, h3 in the paper.        */

/* ********************************************************************************************** */
/*  Displays: transfer characteristics and point gammas                                           */
/* ********************************************************************************************** */

/*!
 *  \brief Set up an SDR display: a power law with a black level, as in BT.1886.
 *
 *  \details
 *  The transfer characteristic has the form of BT.1886, Annex 1, with the display gamma as a parameter:
 *
 *      L = Lw ((v + v0) / (1 + v0))^gamma_d,    v0 = rho / (1 - rho),    rho = (Lb / Lw)^(1/gamma_d),
 *
 *  where v is the normalised pixel value, Lw is the peak luminance, Lb is the black level and gamma_d is
 *  the display gamma. The term v0 is the black level lift, which BT.1886 calls b. The function computes it
 *  once and stores it in the display. The display gamma is 2.4 in BT.1886 and about 2.2 for sRGB displays.
 *
 *  \param[out] d      Display to fill. It must not be NULL.
 *  \param[in]  peak   Peak luminance Lw in cd/m^2, positive.
 *  \param[in]  black  Black level Lb in cd/m^2, non-negative and below the peak.
 *  \param[in]  gamma  Display gamma, positive.
 *  \return 0 on success, 1 if d is NULL or a parameter is out of range.
 */
int hdrssim_set_sdr(hdrssim_display *d, double peak, double black, double gamma)
{
    double rho;
    if (d == NULL || !(peak > 0.0) || !(black >= 0.0) || !(black < peak) || !(gamma > 0.0))
        return 1;
    rho = pow(black / peak, 1.0 / gamma);
    d->type = HDRSSIM_SDR;
    d->peak = peak;
    d->black = black;
    d->gamma = gamma;
    d->lift = rho / (1.0 - rho);
    return 0;
}

/*!
 *  \brief Set up a display that follows the SMPTE ST 2084 quantizer (PQ).
 *
 *  \details
 *  The pixel values encode absolute luminance from 0 to 10000 cd/m^2. The transfer characteristic has no
 *  parameters.
 *
 *  \param[out] d  Display to fill. It must not be NULL.
 *  \return 0 on success, 1 if d is NULL.
 */
int hdrssim_set_pq(hdrssim_display *d)
{
    if (d == NULL)
        return 1;
    d->type = HDRSSIM_PQ;
    d->peak = PQ_PEAK;
    d->black = 0.0;
    d->gamma = 0.0;
    d->lift = 0.0;
    return 0;
}

/*!
 *  \brief Compute the system gamma of HLG for a display with a given peak luminance.
 *
 *  \details
 *  Follows BT.2100-3, Table 5, Note 5f. The system gamma is 1.2 + 0.42 log10(Lw / 1000) for a peak
 *  luminance Lw from 400 to 2000 cd/m^2, and 1.2 * 1.111^log2(Lw / 1000) outside this range.
 *
 *  \param[in]  peak  Peak luminance Lw in cd/m^2.
 *  \return The system gamma.
 */
static double hlg_system_gamma(double peak)
{
    if (peak >= 400.0 && peak <= 2000.0)
        return 1.2 + 0.42 * log10(peak / 1000.0);
    return 1.2 * pow(1.111, log(peak / 1000.0) / log(2.0));
}

/*!
 *  \brief Set up a display that follows hybrid log-gamma (HLG) of BT.2100.
 *
 *  \details
 *  The transfer characteristic is the HLG reference EOTF of BT.2100-3, Table 5, for achromatic pixels:
 *
 *      L = Lw E^gs,    E = E'^2 / 3                         for E' <= 1/2,
 *                      E = (exp((E' - h3) / h1) + h2) / 12  for E' >  1/2,
 *      E' = (1 - beta) v + beta,    beta = sqrt(3 (Lb / Lw)^(1/gs)),
 *
 *  where v is the normalised pixel value, Lw is the peak luminance, Lb is the black level and gs is the
 *  system gamma for the peak luminance. The term beta is the black level lift. The function computes gs and
 *  beta once and stores them in the display. The constants are h1 = 0.17883277, h2 = 1 - 4 h1 and
 *  h3 = 0.5 - h1 ln(4 h1), which BT.2100 calls a, b and c.
 *
 *  \param[out] d      Display to fill. It must not be NULL.
 *  \param[in]  peak   Peak luminance Lw in cd/m^2, positive.
 *  \param[in]  black  Black level Lb in cd/m^2, non-negative and below the peak.
 *  \return 0 on success, 1 if d is NULL or a parameter is out of range.
 */
int hdrssim_set_hlg(hdrssim_display *d, double peak, double black)
{
    double gs;
    if (d == NULL || !(peak > 0.0) || !(black >= 0.0) || !(black < peak))
        return 1;
    gs = hlg_system_gamma(peak);
    d->type = HDRSSIM_HLG;
    d->peak = peak;
    d->black = black;
    d->gamma = gs;
    d->lift = sqrt(3.0 * pow(black / peak, 1.0 / gs));
    return 0;
}

/*!
 *  \brief Compute the variable u = v^(1/m2) of the SMPTE ST 2084 quantizer.
 *
 *  \param[in]  v  Normalised pixel value. Values outside [0, 1] are clipped.
 *  \return The variable u.
 */
static double pq_u(double v)
{
    if (v < 0.0)
        v = 0.0;
    if (v > 1.0)
        v = 1.0;
    return pow(v, 1.0 / PQ_M2);
}

/*!
 *  \brief Evaluate the transfer characteristic (EOTF): the luminance of a pixel value.
 *
 *  \details
 *  Computes L = f(V) for the display (formula (2) and Table 1 of the paper):
 *
 *      SDR   Lw ((v + v0) / (1 + v0))^gamma_d
 *      PQ    10000 (max(u - p1, 0) / (p2 - p3 u))^(1/m1),    u = v^(1/m2)
 *      HLG   Lw E^gs,    E = E'^2 / 3                           for E' <= 1/2
 *                        E = (exp((E' - h3) / h1) + h2) / 12    for E' >  1/2
 *
 *  with E' = (1 - beta) v + beta for HLG. Here v is the normalised pixel value, and m1, m2, p1, p2 and p3
 *  are the constants of the quantizer. The other symbols are those of hdrssim_set_sdr() and
 *  hdrssim_set_hlg().
 *
 *  \param[in]  d  Display.
 *  \param[in]  v  Normalised pixel value. PQ clips it to [0, 1].
 *  \return The luminance in cd/m^2.
 */
double hdrssim_eotf(const hdrssim_display *d, double v)
{
    double u, t, ep, e;
    switch (d->type) {
    case HDRSSIM_SDR:
        t = (v + d->lift) / (1.0 + d->lift);
        if (t < 0.0)
            t = 0.0;
        return d->peak * pow(t, d->gamma);
    case HDRSSIM_PQ:
        u = pq_u(v);
        t = u - PQ_P1;
        if (t < 0.0)
            t = 0.0;
        return PQ_PEAK * pow(t / (PQ_P2 - PQ_P3 * u), 1.0 / PQ_M1);
    case HDRSSIM_HLG:
        ep = (1.0 - d->lift) * v + d->lift;
        if (ep < 0.0)
            ep = 0.0;
        if (ep <= 0.5)
            e = ep * ep / 3.0;
        else
            e = (exp((ep - HLG_H3) / HLG_H1) + HLG_H2) / 12.0;
        return d->peak * pow(e, d->gamma);
    }
    return 0.0; /* unknown type of display */
}

/*!
 *  \brief Evaluate the inverse of the transfer characteristic: the pixel value of a luminance.
 *
 *  \details
 *  Computes V = f^-1(L). For PQ the luminance is clipped to [0, 10000] cd/m^2. For HLG it is clipped to the
 *  range of the display, from the black level to the peak. In both cases the pixel value is in [0, 1]. For
 *  an SDR display the pixel value is not clipped: it is above 1 for a luminance above the peak, and below
 *  0 for a luminance below the black level.
 *
 *  \param[in]  d  Display.
 *  \param[in]  l  Luminance in cd/m^2.
 *  \return The normalised pixel value.
 */
double hdrssim_eotf_inverse(const hdrssim_display *d, double l)
{
    double t, e, ep, v;
    switch (d->type) {
    case HDRSSIM_SDR:
        if (l < 0.0)
            l = 0.0;
        return (1.0 + d->lift) * pow(l / d->peak, 1.0 / d->gamma) - d->lift;
    case HDRSSIM_PQ:
        if (l < 0.0)
            l = 0.0;
        if (l > PQ_PEAK)
            l = PQ_PEAK;
        t = pow(l / PQ_PEAK, PQ_M1);
        return pow((PQ_P1 + PQ_P2 * t) / (1.0 + PQ_P3 * t), PQ_M2);
    case HDRSSIM_HLG:
        if (l < d->black)
            l = d->black;
        if (l > d->peak)
            l = d->peak;
        e = pow(l / d->peak, 1.0 / d->gamma);
        if (e <= 1.0 / 12.0)
            ep = sqrt(3.0 * e);
        else
            ep = HLG_H1 * log(12.0 * e - HLG_H2) + HLG_H3;
        v = (ep - d->lift) / (1.0 - d->lift);
        if (v < 0.0)
            v = 0.0;
        if (v > 1.0)
            v = 1.0;
        return v;
    }
    return 0.0; /* unknown type of display */
}

/*!
 *  \brief Compute the point gamma: the slope of the transfer characteristic on logarithmic axes.
 *
 *  \details
 *  Computes gamma(V) = d ln f(V) / d ln V in closed form (formula (3) and Table 1 of the paper):
 *
 *      SDR   gamma_d v / (v + v0)
 *      PQ    (p2 - p1 p3) u / (m1 m2 (u - p1) (p2 - p3 u)),    u = v^(1/m2)
 *      HLG   2 gs (1 - beta) v / E'                                   for E' <= 1/2
 *            gs (1 - beta) v / (h1 (1 + h2 exp((h3 - E') / h1)))      for E' >  1/2
 *
 *  with the symbols of hdrssim_eotf(). A small relative change of the pixel value changes the luminance by
 *  gamma(V) times that relative amount.
 *
 *  \param[in]  d  Display.
 *  \param[in]  v  Normalised pixel value, non-negative.
 *  \return The point gamma at v.
 */
double hdrssim_point_gamma(const hdrssim_display *d, double v)
{
    double u, t, ep;
    switch (d->type) {
    case HDRSSIM_SDR:
        if (v + d->lift <= 0.0)
            return d->gamma;                /* limit at v = 0 without a black level */
        return d->gamma * v / (v + d->lift);
    case HDRSSIM_PQ:
        u = pq_u(v);
        t = u - PQ_P1;
        if (t < 1e-300)
            t = 1e-300;
        return (PQ_P2 - PQ_P1 * PQ_P3) * u / (PQ_M1 * PQ_M2 * t * (PQ_P2 - PQ_P3 * u));
    case HDRSSIM_HLG:
        ep = (1.0 - d->lift) * v + d->lift;
        if (ep <= 0.0)
            return 2.0 * d->gamma;          /* limit at v = 0 without a black level */
        if (ep <= 0.5)
            return 2.0 * d->gamma * (1.0 - d->lift) * v / ep;
        return d->gamma * (1.0 - d->lift) * v / (HLG_H1 * (1.0 + HLG_H2 * exp((HLG_H3 - ep) / HLG_H1)));
    }
    return 0.0; /* unknown type of display */
}

/* ********************************************************************************************** */
/*  Constants of SSIM for a display                                                               */
/* ********************************************************************************************** */

/*!
 *  \brief Compute the target: the threshold of the reference display, held constant above its white.
 *
 *  \details
 *  On the reference display the constant Kk sets the threshold gref Kk (Lref / L)^(1/gref) at the mean
 *  luminance L. This threshold is the target for every other display. The reference display shows no
 *  luminance above its white Lref, and for a higher luminance the target keeps its value at Lref
 *  (formula (16) of the paper):
 *
 *      ck*(L) = gref Kk (Lref / min(L, Lref))^(1/gref),    k = 1, 2.
 *
 *  The target is proportional to the constant Kk, and the function returns it for Kk = 1. A luminance below
 *  1e-9 cd/m^2 is raised to that value, which keeps the target finite at black.
 *
 *  \param[in]  l  Mean luminance of the patch in cd/m^2.
 *  \return The target divided by the constant, ck*(L) / Kk.
 */
static double target(double l)
{
    if (l < 1e-9)
        l = 1e-9;
    if (l > HDRSSIM_L_REF)
        l = HDRSSIM_L_REF;
    return HDRSSIM_GAMMA_REF * pow(HDRSSIM_L_REF / l, 1.0 / HDRSSIM_GAMMA_REF);
}

/*!
 *  \brief Compute the constants C1 and C2 of SSIM for a display, for a patch with a given mean pixel value.
 *
 *  \details
 *  Evaluates formulas (17) and (18) of the paper, for normalised pixel values (Vw = 1):
 *
 *      C2 = [c2*(L) v / gamma(v)]^2,
 *      C1 = [c1*(L) v / gamma(v)]^2 + 2 v^2 max{(gref / gamma(v))^2 - 1, 0}.
 *
 *  Here v is the mean pixel value of the patch, L = f(v) is its luminance, gamma(v) is the point gamma of
 *  the display, c1* and c2* are the targets of formula (16), and gref is the gamma of the reference
 *  display. For pixel values on another scale, multiply both constants by Vw^2.
 *
 *  Three guards keep the formulas finite at black. A mean pixel value below 1e-6 is raised to 1e-6, a point
 *  gamma below 1e-6 is raised to 1e-6, and target() raises a luminance below 1e-9 cd/m^2 to that value.
 *  The guards act only on patches at black: patches darker than 1e-9 cd/m^2 on a display without a black
 *  level, and patches with a mean pixel value below 1e-6 on a display with a black level.
 *
 *  For an SDR display with the gamma of the reference display the two formulas have a closed form, and the
 *  function evaluates this form (formulas (20) to (22) of the paper):
 *
 *      C2    = K2^2 max(v + v0, kappa)^2,
 *      C1    = K1^2 max(v + v0, kappa)^2 + 2 v0 (2 v + v0),
 *      kappa = (1 + v0) (Lref / Lw)^(1/gref),
 *
 *  where v0 is the black level lift of the display, Lw is its peak luminance, and kappa is the value of
 *  v + v0 at the reference white Lref. The closed form is exact and needs no guard. SSIM with these
 *  constants gives the same score as SSIM with the original constants on the reference display, for the
 *  same luminances up to Lref. For the reference display itself the constants are C1 = K1^2 max(v, 1)^2
 *  and C2 = K2^2 max(v, 1)^2, which are the original constants for pixel values up to 1.
 *
 *  \param[in]  d   Display.
 *  \param[in]  v   Normalised mean pixel value of the patch. In SSIM it is the average of the means of the
 *                  two patches (formula (19) of the paper).
 *  \param[out] c1  Constant C1 of the mean factor.
 *  \param[out] c2  Constant C2 of the variance factor.
 */
void hdrssim_constants(const hdrssim_display *d, double v, double *c1, double *c2)
{
    double l, g, r, t, q, kappa, m;

    /* SDR display with the gamma of the reference display: the closed form, formulas (20) to (22). */
    if (d->type == HDRSSIM_SDR && fabs(d->gamma - HDRSSIM_GAMMA_REF) <= 1e-12) 
    {
        kappa = (1.0 + d->lift) * pow(HDRSSIM_L_REF / d->peak, 1.0 / HDRSSIM_GAMMA_REF);
        m = v + d->lift;
        if (m < kappa)
            m = kappa;
        *c2 = (HDRSSIM_K2 * m) * (HDRSSIM_K2 * m);
        *c1 = (HDRSSIM_K1 * m) * (HDRSSIM_K1 * m) + 2.0 * d->lift * (2.0 * v + d->lift);
        return;
    }

    /* Every other display: formulas (17) and (18). */
    if (v < V_MIN) v = V_MIN;
    l = hdrssim_eotf(d, v);
    g = hdrssim_point_gamma(d, v);
    if (g < 1e-6) g = 1e-6;
    r = v / g;                              /* v / gamma(v) */
    t = target(l) * r;                      /* ck*(L) v / gamma(v) for Kk = 1 */
    q = HDRSSIM_GAMMA_REF / g;
    q = q * q - 1.0;                        /* (gref / gamma(v))^2 - 1 */
    if (q < 0.0)
        q = 0.0;
    *c2 = (HDRSSIM_K2 * t) * (HDRSSIM_K2 * t);
    *c1 = (HDRSSIM_K1 * t) * (HDRSSIM_K1 * t) + 2.0 * v * v * q;
}

/* ********************************************************************************************** */
/*  The metric                                                                                    */
/* ********************************************************************************************** */

/*!
 *  \brief Fill the Gaussian window of TAPS taps with the standard deviation SIGMA, normalised to unit sum.
 *
 *  \param[out] w  Window: TAPS values.
 */
static void window(double *w)
{
    double x, s;
    int k;
    s = 0.0;
    for (k = 0; k < TAPS; k++) {
        x = (double)(k - RADIUS);
        w[k] = exp((-0.5 / (SIGMA * SIGMA)) * x * x);
        s += w[k];
    }
    for (k = 0; k < TAPS; k++)
        w[k] /= s;
}

/*!
 *  \brief Run the horizontal pass of the window over one row of the two images.
 *
 *  \details
 *  Computes, for every pixel of the row, the sums of a, b, a^2, b^2 and a b along the row, weighted by the
 *  window. Beyond its two edges the row is continued by reflection, with the edge sample repeated:
 *
 *      d c b a | a b c d | d c b a.
 *
 *  \param[in]  a      Row of the reference image.
 *  \param[in]  b      Row of the distorted image.
 *  \param[in]  width  Number of pixels in the row, at least TAPS.
 *  \param[in]  win    Window: TAPS values.
 *  \param[out] out    The five sums, one after another: MOMENTS arrays of width values each.
 */
static void filter_row(const double *a, const double *b, int width, const double *win, double *out)
{
    double sa, sb, saa, sbb, sab, va, vb, g;
    int x, k, j;
    for (x = 0; x < width; x++) {
        sa = sb = saa = sbb = sab = 0.0;
        for (k = -RADIUS; k <= RADIUS; k++) {
            j = x + k;
            if (j < 0) j = -j - 1;                       /* reflection at the left edge: sample -1 - m is sample m */
            else if (j >= width) j = 2 * width - 1 - j;  /* reflection at the right edge: sample width + m is sample width - 1 - m */
            va = a[j];
            vb = b[j];
            g = win[k + RADIUS];
            sa += g * va;
            sb += g * vb;
            saa += g * va * va;
            sbb += g * vb * vb;
            sab += g * va * vb;
        }
        out[x] = sa;
        out[width + x] = sb;
        out[2 * width + x] = saa;
        out[3 * width + x] = sbb;
        out[4 * width + x] = sab;
    }
}

/*!
 *  \brief Compute SSIM of two images, with the constants set for a display.
 *
 *  \details
 *  Computes SSIM on the pixel values in which the content is given. The display is the one on which the
 *  content is assumed to be seen. The constants are set at every position of the window by
 *  hdrssim_constants(), from the average of the means of the two patches (formula (19) of the paper).
 *
 *  For the reference display (SDR, gamma 2.2, peak 100 cd/m^2, no black level) the constants are the
 *  original ones, and the function gives SSIM with the original constants. For content given as luminance,
 *  encode the luminance for the reference display with hdrssim_eotf_inverse() and pass the reference
 *  display. A luminance above the reference white then has a pixel value above 1.
 *
 *  The window is a separable 11 x 11 Gaussian with a standard deviation of 1.5 pixels. It is evaluated at
 *  every pixel, with the images extended by reflection at the borders. The images must be at least as
 *  large as the window. The rows are processed in a single pass. A horizontal pass gives five moments
 *  under the window for every pixel of a row: two means and three second moments. A ring buffer keeps the
 *  moments of the last TAPS rows, and a vertical pass over the ring buffer gives the moments of one output
 *  row. The working memory is therefore proportional to the width of the images.
 *
 *  \param[in]  a       Reference image: width * height normalised pixel values in row order.
 *  \param[in]  b       Distorted image, of the same size.
 *  \param[in]  width   Image width in pixels, at least 11.
 *  \param[in]  height  Image height in pixels, at least 11.
 *  \param[in]  d       Display.
 *  \param[out] ssim    SSIM of the two images: the mean of the SSIM map.
 *  \param[out] map     SSIM map: width * height values in row order. Pass NULL if it is not needed.
 *  \return 0 on success, 1 on invalid arguments, 2 if memory cannot be allocated.
 */
int hdrssim_ssim(const double *a, const double *b, int width, int height, const hdrssim_display *d,
                 double *ssim, double *map)
{
    double win[TAPS];
    double *ring, *mom;
    const double *pa, *pb, *src;
    double total, rowsum, g, ma, mb, saa, sbb, sab, v, c1, c2, val;
    int x, y, yo, k, r, n;

    if (a == NULL || b == NULL || d == NULL || ssim == NULL || width < TAPS || height < TAPS)
        return 1;

    /* Working memory: the moments of TAPS rows in a ring buffer, and the moments of one output row. */
    n = MOMENTS * width;
    ring = (double *)malloc((size_t)(TAPS + 1) * (size_t)n * sizeof(double));
    if (ring == NULL)
        return 2;
    mom = ring + (size_t)TAPS * (size_t)n;
    window(win);
    total = 0.0;

    /* Process image: */
    for (y = 0; y < height + RADIUS; y++) 
    {
        /* Horizontal pass over the incoming row. */
        if (y < height) {
            pa = a + (size_t)y * (size_t)width;
            pb = b + (size_t)y * (size_t)width;
            filter_row(pa, pb, width, win, ring + (size_t)(y % TAPS) * (size_t)n);
        }

        /* Vertical pass for the output row yo, once the rows up to yo + RADIUS are in the ring. */
        yo = y - RADIUS;
        if (yo < 0)
            continue;
        for (x = 0; x < n; x++)
            mom[x] = 0.0;
        for (k = -RADIUS; k <= RADIUS; k++) {
            r = yo + k;
            if (r < 0) r = -r - 1;                         /* reflection at the top edge: row -1 - m is row m */
            else if (r >= height) r = 2 * height - 1 - r;  /* reflection at the bottom edge: row height + m is row height - 1 - m */
            src = ring + (size_t)(r % TAPS) * (size_t)n;
            g = win[k + RADIUS];
            for (x = 0; x < n; x++)
                mom[x] += g * src[x];
        }

        /* Compute SSIM at every pixel of the row. */
        rowsum = 0.0;
        for (x = 0; x < width; x++) 
        {
            /* retrieve moments:*/
            ma = mom[x];
            mb = mom[width + x];
            saa = mom[2 * width + x] - ma * ma;
            sbb = mom[3 * width + x] - mb * mb;
            sab = mom[4 * width + x] - ma * mb;
            /* compute consrants: */
            v = 0.5 * (ma + mb);                    /* formula (19) of the paper */
            hdrssim_constants(d, v, &c1, &c2);
			/* compute SSIM: */
            val = ((2.0 * ma * mb + c1) * (2.0 * sab + c2)) / ((ma * ma + mb * mb + c1) * (saa + sbb + c2));
            if (map != NULL)
                map[(size_t)yo * (size_t)width + (size_t)x] = val;
            rowsum += val;
        }
        total += rowsum;
    }
    *ssim = total / ((double)width * (double)height);
    free(ring);
    return 0;
}
