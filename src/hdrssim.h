/*!
 *  \file       hdrssim.h
 *  \brief      HDR-SSIM: SSIM with constants set for the display. Public interface.
 *
 *  \details
 *  This library implements the formulas of the paper
 *
 *      Y. A. Reznik, "The Hidden Gamma in SSIM: Contrasts and Contrast Thresholds behind a Pixel-Value
 *      Metric", IS&T Electronic Imaging, 2027.
 *
 *  SSIM is the product of a mean factor, which has the constant C1, and a variance factor, which has the
 *  constant C2. The paper shows that the constants set contrast thresholds, and that the same constants
 *  set different thresholds on different displays. The original constants were chosen for SDR content. The
 *  reference display is an SDR display with the gamma 2.2, white at 100 cd/m^2 and no black level. For
 *  another display the paper gives the constants that set the thresholds of the reference display.
 *
 *  A display is described by its transfer characteristic L = f(V), which maps a pixel value V to a
 *  luminance L. The point gamma of a display is the slope of its transfer characteristic on logarithmic
 *  axes. The library has three types of display: SDR displays, the SMPTE ST 2084 quantizer (PQ) and
 *  hybrid log-gamma (HLG). For each type it computes the transfer characteristic, the point gamma, the
 *  constants C1 and C2 for the display, and SSIM with these constants.
 *
 *  All pixel values are normalised: the pixel value of black is 0 and the pixel value of white is Vw = 1.
 *  The caller maps the code values of an image to this scale. The range of the code values, full or
 *  narrow, is therefore not a parameter of a display. Luminances are in cd/m^2.
 *
 *  Each function is documented in full with its implementation in hdrssim.c.
 *
 *  \version    1.0
 *  \date       December 2026
 *  \author     Yuriy A. Reznik <yreznik@mit.edu>
 *  \copyright  (C) 2026 Yuriy A. Reznik.
 *  \license    MIT License (see the LICENSE file).
 */

#ifndef HDRSSIM_H
#define HDRSSIM_H

#ifdef __cplusplus
extern "C" {
#endif

/*! Constant K1 of SSIM. The original constant of the mean factor is C1 = (K1 Vw)^2. */
#define HDRSSIM_K1 0.01
/*! Constant K2 of SSIM. The original constant of the variance factor is C2 = (K2 Vw)^2. */
#define HDRSSIM_K2 0.03

/*! Gamma of the reference display. */
#define HDRSSIM_GAMMA_REF 2.2
/*! Luminance of white on the reference display, in cd/m^2. The reference display has no black level. */
#define HDRSSIM_L_REF 100.0

/*! Type of display: SDR display, a power law with a black level as in BT.1886. */
#define HDRSSIM_SDR 0
/*! Type of display: SMPTE ST 2084 quantizer (PQ). */
#define HDRSSIM_PQ 1
/*! Type of display: hybrid log-gamma (HLG) of BT.2100. */
#define HDRSSIM_HLG 2

/*! A display: the parameters of its transfer characteristic, and values derived from them. */
typedef struct hdrssim_display {
    int    type;    /*!< Type of display: HDRSSIM_SDR, HDRSSIM_PQ or HDRSSIM_HLG.                       */
    double peak;    /*!< Peak luminance Lw, in cd/m^2.                                                  */
    double black;   /*!< Black level Lb, in cd/m^2.                                                     */
    double gamma;   /*!< SDR: display gamma. HLG: system gamma, derived from the peak. PQ: not used.    */
    double lift;    /*!< Black level lift: derived from the peak, the black level and the gamma.        */
} hdrssim_display;

/* Set up an SDR display: a power law with a black level, as in BT.1886. */
int hdrssim_set_sdr(hdrssim_display *d, double peak, double black, double gamma);

/* Set up a display that follows the SMPTE ST 2084 quantizer (PQ). */
int hdrssim_set_pq(hdrssim_display *d);

/* Set up a display that follows hybrid log-gamma (HLG) of BT.2100. */
int hdrssim_set_hlg(hdrssim_display *d, double peak, double black);

/* Transfer characteristic (EOTF): the luminance of a pixel value. */
double hdrssim_eotf(const hdrssim_display *d, double v);

/* Inverse of the transfer characteristic: the pixel value of a luminance. */
double hdrssim_eotf_inverse(const hdrssim_display *d, double l);

/* Point gamma: the slope of the transfer characteristic on logarithmic axes. */
double hdrssim_point_gamma(const hdrssim_display *d, double v);

/* Constants C1 and C2 of SSIM for a display, for a patch with the mean pixel value v. */
void hdrssim_constants(const hdrssim_display *d, double v, double *c1, double *c2);

/* SSIM of two images, with the constants set for a display. */
int hdrssim_ssim(const double *a, const double *b, int width, int height, const hdrssim_display *d,
                 double *ssim, double *map);

#ifdef __cplusplus
}
#endif

#endif /* HDRSSIM_H */
