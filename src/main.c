/*!
 *  \file       main.c
 *  \brief      Command-line tool: SSIM of two images or videos with the constants set for a display.
 *
 *  \details
 *  The tool uses the HDR-SSIM library, which implements the formulas of the paper
 *
 *      Y. A. Reznik, "The Hidden Gamma in SSIM: Contrasts and Contrast Thresholds behind a Pixel-Value
 *      Metric", IS&T Electronic Imaging, 2027.
 *
 *  Usage:
 *
 *      hdrssim [options] REFERENCE DISTORTED
 *
 *  The two files are of the same format and size:
 *
 *      PGM   binary grey image (P5) of 8 to 16 bits: pixel values
 *      Y4M   YUV4MPEG2 video of 8 to 16 bits: the pixel values of the luma plane of every frame
 *      PFM   floating-point grey image (Pf): luminance in cd/m^2
 *
 *  Options:
 *
 *      -d TYPE    type of display: sdr, pq or hlg, or lum for luminance without a display
 *                 (default: sdr for pixel values, lum for luminance)
 *      -p PEAK    peak luminance in cd/m^2 (default: 100 for sdr, 1000 for hlg)
 *      -b BLACK   black level in cd/m^2 (default: 0)
 *      -g GAMMA   gamma of an SDR display (default: 2.2)
 *      -r RANGE   range of the code values: full or narrow
 *                 (default: full for PGM, narrow for Y4M unless its header says XCOLORRANGE=FULL)
 *      -h         print the usage
 *
 *  Pixel values. A PGM or Y4M file holds code values. The tool maps the code value of black to 0 and the
 *  code value of white to 1, and clips the result to [0, 1]. In the full range these two code values are 0
 *  and the largest code value. In the narrow range they are 16 and 235, scaled to the bit depth. The range
 *  belongs to the encoding of the pixel values. It is not a parameter of the display, and the library does
 *  not see it. For every frame the tool prints two scores: SSIM with the constants for the display, and
 *  SSIM with the original constants, which are the constants for the reference display.
 *
 *  Luminance. With the type lum the tool encodes the luminance for the reference display, where a
 *  luminance above the reference white gets a pixel value above 1. It prints one score: SSIM with the
 *  constants for the reference display. With another type the tool converts the luminance to the pixel
 *  values of that display, clips them to [0, 1], and prints the two scores as for pixel values.
 *
 *  For more than one frame the tool also prints the means of the scores over the frames. It exits with
 *  status 0 on success and with status 1 on an error.
 *
 *  \version    1.0
 *  \date       December 2026
 *  \author     Yuriy A. Reznik <yreznik@mit.edu>
 *  \copyright  (C) 2026 Yuriy A. Reznik.
 *  \license    MIT License (see the LICENSE file).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "hdrssim.h"

/* ********************************************************************************************** */
/*  Constants and types                                                                           */
/* ********************************************************************************************** */

/* File formats: */
#define FMT_PGM 0               /*!< Binary grey image (P5): pixel values.                              */
#define FMT_PFM 1               /*!< Floating-point grey image (Pf): luminance.                         */
#define FMT_Y4M 2               /*!< YUV4MPEG2 video: pixel values of the luma plane.                   */

/*! \brief Type of display for luminance without a display. Its value follows the types of the library. */
#define TYPE_LUM 3

/* Ranges of the code values: */
#define RANGE_AUTO 0            /*!< Chosen from the format of the file and its header.                 */
#define RANGE_FULL 1            /*!< Full range: from 0 to the largest code value.                      */
#define RANGE_NARROW 2          /*!< Narrow range: from 16 to 235, scaled to the bit depth.             */

/*!
 *  \brief An input file: the open file and what its header says.
 */
typedef struct {
    FILE *f;                    /*!< Open file.                                                         */
    const char *path;           /*!< Path of the file, for messages.                                    */
    int format;                 /*!< FMT_PGM, FMT_PFM or FMT_Y4M.                                       */
    int width,                  /*!< Image width in pixels.                                             */
        height;                 /*!< Image height in pixels.                                            */
    int depth;                  /*!< PGM, Y4M: bits per sample.                                         */
    long maxval;                /*!< PGM: largest code value.                                           */
    int little;                 /*!< PFM: samples are little-endian.                                    */
    double scale;               /*!< PFM: scale factor of the samples.                                  */
    unsigned long chroma;       /*!< Y4M: bytes of chroma that follow the luma plane of a frame.        */
    int full;                   /*!< Y4M: the header says XCOLORRANGE=FULL.                             */
    int done;                   /*!< PGM, PFM: the single frame has been read.                          */
} input;

/* ********************************************************************************************** */
/*  Command line                                                                                  */
/* ********************************************************************************************** */

/*!
 *  \brief Print the usage of the tool to the standard output.
 */
static void usage(void)
{
    printf("Usage: hdrssim [options] REFERENCE DISTORTED\n"
           "\n"
           "SSIM of two images or videos with the constants set for a display.\n"
           "\n"
           "Files (both of the same format and size):\n"
           "  PGM   binary grey image (P5), 8 to 16 bits: pixel values\n"
           "  Y4M   YUV4MPEG2 video, 8 to 16 bits: pixel values of the luma plane of every frame\n"
           "  PFM   floating-point grey image (Pf): luminance in cd/m^2\n"
           "\n"
           "Options:\n");
    printf("  -d TYPE    type of display: sdr, pq or hlg, or lum for luminance without a display\n"
           "             (default: sdr for pixel values, lum for luminance)\n"
           "  -p PEAK    peak luminance in cd/m^2 (default: 100 for sdr, 1000 for hlg)\n"
           "  -b BLACK   black level in cd/m^2 (default: 0)\n"
           "  -g GAMMA   gamma of an SDR display (default: 2.2)\n"
           "  -r RANGE   range of the code values: full or narrow\n"
           "             (default: full for PGM, narrow for Y4M unless its header says XCOLORRANGE=FULL)\n"
           "  -h         this text\n");
}

/* ********************************************************************************************** */
/*  Input files                                                                                   */
/* ********************************************************************************************** */

/*!
 *  \brief Read the next token of a PNM header.
 *
 *  \details
 *  Tokens are separated by white space. A comment runs from the number sign to the end of its line and is
 *  skipped. The function also reads the single white-space character that follows the token. After the
 *  last token of a header, the samples of the image begin right behind this character.
 *
 *  \param[in,out] f     File, positioned in its header.
 *  \param[out]    buf   Token, as a string. A longer token is cut to size - 1 characters.
 *  \param[in]     size  Size of buf in characters.
 *  \return The length of the token, 0 at the end of the file.
 */
static int pnm_token(FILE *f, char *buf, int size)
{
    int c, n;
    n = 0;
    c = fgetc(f);
    while (c != EOF) {
        if (c == '#') {
            while (c != EOF && c != '\n')
                c = fgetc(f);
        } else if (c == ' ' || c == '\t' || c == '\n' || c == '\r') {
            c = fgetc(f);
        } else {
            break;
        }
    }
    while (c != EOF && c != ' ' && c != '\t' && c != '\n' && c != '\r') {
        if (n < size - 1)
            buf[n++] = (char)c;
        c = fgetc(f);
    }
    buf[n] = '\0';
    return n;                   /* the white-space character after the token has been read */
}

/*!
 *  \brief Count the bits needed for the code values from 0 to maxval.
 *
 *  \param[in]  maxval  Largest code value, positive.
 *  \return The number of bits.
 */
static int bits_of(long maxval)
{
    int b;
    b = 1;
    while ((1L << b) <= maxval)
        b++;
    return b;
}

/*!
 *  \brief Parse the colour space tag of a Y4M header.
 *
 *  \details
 *  Sets the bit depth and the number of bytes of chroma that follow the luma plane of every frame. The tag
 *  starts with mono, 420, 422, 444, 444alpha or 411. A bit depth above 8 comes next, as in 420p10, 422p12,
 *  444p16, mono10, mono12 and mono16.
 *
 *  \param[in]     tag  Colour space tag: the text after the letter C in the header.
 *  \param[in,out] in   Input file. Its width and height are read, and its depth and chroma are set.
 *  \return 0 on success, 1 if the tag or the bit depth is not supported.
 */
static int y4m_colorspace(const char *tag, input *in)
{
    unsigned long w, h, cw, ch, samples;
    const char *p;
    w = (unsigned long)in->width;
    h = (unsigned long)in->height;
    cw = (w + 1) / 2;
    ch = (h + 1) / 2;
    in->depth = 8;
    if (strncmp(tag, "mono", 4) == 0) {
        samples = 0;
        p = tag + 4;
    } else if (strncmp(tag, "420", 3) == 0) {
        samples = 2 * cw * ch;
        p = tag + 3;
    } else if (strncmp(tag, "422", 3) == 0) {
        samples = 2 * cw * h;
        p = tag + 3;
    } else if (strncmp(tag, "444alpha", 8) == 0) {
        samples = 3 * w * h;
        p = tag + 8;
    } else if (strncmp(tag, "444", 3) == 0) {
        samples = 2 * w * h;
        p = tag + 3;
    } else if (strncmp(tag, "411", 3) == 0) {
        samples = 2 * ((w + 3) / 4) * h;
        p = tag + 3;
    } else {
        return 1;
    }
    if (*p == 'p' && p[1] >= '0' && p[1] <= '9')
        in->depth = atoi(p + 1);        /* 420p10, 422p12, 444p16 */
    else if (*p >= '0' && *p <= '9')
        in->depth = atoi(p);            /* mono10, mono12, mono16 */
    if (in->depth < 8 || in->depth > 16)
        return 1;
    in->chroma = samples * (unsigned long)(in->depth > 8 ? 2 : 1);
    return 0;
}

/*!
 *  \brief Open a file and read its header.
 *
 *  \details
 *  The format of the file is recognised from its first bytes: YUV4MPEG2 for Y4M, P5 for PGM and Pf for PFM.
 *  On an error the function prints a message to the standard error stream.
 *
 *  \param[in]  path  Path of the file.
 *  \param[out] in    Input file, filled from the header.
 *  \return 0 on success, 1 if the file cannot be opened or its header is not supported.
 */
static int open_input(const char *path, input *in)
{
    char line[512], tok[64];
    char *p;
    int c, n;
    memset(in, 0, sizeof(*in));
    in->path = path;
    in->f = fopen(path, "rb");
    if (in->f == NULL) {
        fprintf(stderr, "hdrssim: cannot open %s\n", path);
        return 1;
    }
    c = fgetc(in->f);
    if (c == 'Y') {
        /* YUV4MPEG2 W<width> H<height> F<rate> I<interlacing> A<aspect> C<colour space> X<extension> */
        line[0] = (char)c;
        n = 1;
        while ((c = fgetc(in->f)) != EOF && c != '\n') {
            if (n < (int)sizeof(line) - 1)
                line[n++] = (char)c;
        }
        line[n] = '\0';
        if (strncmp(line, "YUV4MPEG2", 9) != 0) {
            fprintf(stderr, "hdrssim: %s is not a PGM, PFM or Y4M file\n", path);
            return 1;
        }
        in->format = FMT_Y4M;
        strcpy(tok, "420");
        for (p = strtok(line + 9, " "); p != NULL; p = strtok(NULL, " ")) {
            if (p[0] == 'W')
                in->width = atoi(p + 1);
            else if (p[0] == 'H')
                in->height = atoi(p + 1);
            else if (p[0] == 'C' && strlen(p + 1) < sizeof(tok))
                strcpy(tok, p + 1);
            else if (strcmp(p, "XCOLORRANGE=FULL") == 0)
                in->full = 1;
        }
        if (in->width <= 0 || in->height <= 0 || y4m_colorspace(tok, in) != 0) {
            fprintf(stderr, "hdrssim: unsupported Y4M header in %s\n", path);
            return 1;
        }
        return 0;
    }
    if (c != 'P') {
        fprintf(stderr, "hdrssim: %s is not a PGM, PFM or Y4M file\n", path);
        return 1;
    }
    c = fgetc(in->f);
    if (c == '5') {
        in->format = FMT_PGM;
        if (pnm_token(in->f, tok, sizeof(tok)) > 0)
            in->width = atoi(tok);
        if (pnm_token(in->f, tok, sizeof(tok)) > 0)
            in->height = atoi(tok);
        if (pnm_token(in->f, tok, sizeof(tok)) > 0)
            in->maxval = atol(tok);
        /* 8 to 16 bits: the largest code value is from 128 to 65535 */
        if (in->width <= 0 || in->height <= 0 || in->maxval < 128 || in->maxval > 65535L) {
            fprintf(stderr, "hdrssim: unsupported PGM header in %s\n", path);
            return 1;
        }
        in->depth = bits_of(in->maxval);
        return 0;
    }
    if (c == 'f') {
        in->format = FMT_PFM;
        if (pnm_token(in->f, tok, sizeof(tok)) > 0)
            in->width = atoi(tok);
        if (pnm_token(in->f, tok, sizeof(tok)) > 0)
            in->height = atoi(tok);
        if (pnm_token(in->f, tok, sizeof(tok)) > 0)
            in->scale = atof(tok);
        if (in->width <= 0 || in->height <= 0 || in->scale == 0.0) {
            fprintf(stderr, "hdrssim: bad PFM header in %s\n", path);
            return 1;
        }
        in->little = in->scale < 0.0;
        if (in->scale < 0.0)
            in->scale = -in->scale;
        return 0;
    }
    fprintf(stderr, "hdrssim: %s is not a grey PGM (P5) or PFM (Pf) file\n", path);
    return 1;
}

/*!
 *  \brief Convert four bytes of an IEEE 754 single-precision number to a double.
 *
 *  \param[in]  q       The four bytes, in the order of the file.
 *  \param[in]  little  Nonzero if the bytes are in little-endian order.
 *  \return The number.
 */
static double float_of_bytes(const unsigned char *q, int little)
{
    union {
        float f;
        unsigned char c[4];
    } u;
    unsigned int one;
    int host_little, i;
    one = 1;
    host_little = *(const unsigned char *)&one == 1;
    for (i = 0; i < 4; i++)
        u.c[i] = (little == host_little) ? q[i] : q[3 - i];
    return (double)u.f;
}

/*!
 *  \brief Read the next frame of a file as sample values.
 *
 *  \details
 *  For PGM and Y4M the samples are the code values of the grey or luma plane. The chroma planes of a Y4M
 *  frame are skipped. For PFM the samples are luminances: the stored values times the scale factor of the
 *  header. A PFM file stores its rows from bottom to top. The function returns them from top to bottom.
 *
 *  \param[in,out] in     Input file.
 *  \param[out]    plane  Samples: width * height values in row order.
 *  \param[in,out] buf    Work buffer of 4 * width bytes.
 *  \return 1 if a frame was read, 0 at the end of the file, -1 on a read error.
 */
static int read_frame(input *in, double *plane, unsigned char *buf)
{
    unsigned long left, chunk;
    size_t w, bytes;
    double *row;
    int c, x, y;
    w = (size_t)in->width;
    if (in->format == FMT_Y4M) {
        c = fgetc(in->f);
        if (c == EOF)
            return 0;
        if (c != 'F')
            return -1;
        while (c != EOF && c != '\n')       /* FRAME and its parameters */
            c = fgetc(in->f);
        if (c == EOF)
            return -1;
    } else if (in->done) {
        return 0;
    }
    bytes = (in->format == FMT_PFM) ? 4 : (size_t)(in->depth > 8 ? 2 : 1);
    for (y = 0; y < in->height; y++) {
        if (fread(buf, bytes, w, in->f) != w)
            return -1;
        row = plane + (size_t)(in->format == FMT_PFM ? in->height - 1 - y : y) * w;
        for (x = 0; x < in->width; x++) {
            if (in->format == FMT_PFM)
                row[x] = in->scale * float_of_bytes(buf + 4 * x, in->little);
            else if (bytes == 1)
                row[x] = (double)buf[x];
            else if (in->format == FMT_PGM)
                row[x] = (double)(((unsigned int)buf[2 * x] << 8) | buf[2 * x + 1]);       /* big-endian */
            else
                row[x] = (double)(((unsigned int)buf[2 * x + 1] << 8) | buf[2 * x]);       /* little-endian */
        }
    }
    if (in->format == FMT_Y4M) {
        left = in->chroma;
        while (left > 0) {
            chunk = left < 4 * (unsigned long)w ? left : 4 * (unsigned long)w;
            if (fread(buf, 1, (size_t)chunk, in->f) != (size_t)chunk)
                return -1;
            left -= chunk;
        }
    } else {
        in->done = 1;
    }
    return 1;
}

/*!
 *  \brief Convert code values to normalised pixel values in [0, 1].
 *
 *  \details
 *  Computes v = (code - code_black) / (code_white - code_black) and clips the result to [0, 1]. In the full
 *  range code_black is 0 and code_white is the largest code value. In the narrow range they are 16 and 235,
 *  scaled to the bit depth. With code_black = 0 and code_white = 1 the function only clips.
 *
 *  \param[in,out] plane       Code values on input, normalised pixel values on output.
 *  \param[in]     count       Number of values.
 *  \param[in]     code_black  Code value of black.
 *  \param[in]     code_white  Code value of white.
 */
static void normalise(double *plane, unsigned long count, double code_black, double code_white)
{
    unsigned long i;
    double v;
    for (i = 0; i < count; i++) {
        v = (plane[i] - code_black) / (code_white - code_black);
        if (v < 0.0)
            v = 0.0;
        if (v > 1.0)
            v = 1.0;
        plane[i] = v;
    }
}

/* ********************************************************************************************** */
/*  Main program                                                                                  */
/* ********************************************************************************************** */

/*!
 *  \brief Run the tool: parse the options, read the two files and print SSIM for every frame.
 *
 *  \param[in]  argc  Number of command-line arguments.
 *  \param[in]  argv  Command-line arguments.
 *  \return 0 on success, 1 on an error.
 */
int main(int argc, char **argv)
{
    static const char *types[] = {"sdr", "pq", "hlg", "lum"};
    input ia, ib;
    hdrssim_display disp, ref;
    double *a, *b;
    unsigned char *buf;
    double peak, black, gamma, code_black, code_white, s1, s2, sum1, sum2;
    unsigned long count, i;
    int type, range, na, nb, frames, arg, err, k;

    /* The options. A negative value marks a parameter that the command line does not set. */
    type = -1;
    range = RANGE_AUTO;
    peak = -1.0;
    black = -1.0;
    gamma = -1.0;
    arg = 1;
    while (arg < argc && argv[arg][0] == '-' && argv[arg][1] != '\0') {
        if (strcmp(argv[arg], "-h") == 0) {
            usage();
            return 0;
        }
        if (arg + 1 >= argc) {
            usage();
            return 1;
        }
        if (strcmp(argv[arg], "-d") == 0) {
            k = 0;
            while (k < 4 && strcmp(argv[arg + 1], types[k]) != 0)
                k++;
            if (k == 4) {
                fprintf(stderr, "hdrssim: unknown display %s\n", argv[arg + 1]);
                return 1;
            }
            type = k;
        } else if (strcmp(argv[arg], "-p") == 0) {
            peak = atof(argv[arg + 1]);
        } else if (strcmp(argv[arg], "-b") == 0) {
            black = atof(argv[arg + 1]);
        } else if (strcmp(argv[arg], "-g") == 0) {
            gamma = atof(argv[arg + 1]);
        } else if (strcmp(argv[arg], "-r") == 0 && strcmp(argv[arg + 1], "full") == 0) {
            range = RANGE_FULL;
        } else if (strcmp(argv[arg], "-r") == 0 && strcmp(argv[arg + 1], "narrow") == 0) {
            range = RANGE_NARROW;
        } else {
            usage();
            return 1;
        }
        arg += 2;                           /* an option and its value */
    }

    /* The two files. */
    if (argc - arg != 2) {
        usage();
        return 1;
    }
    if (open_input(argv[arg], &ia) != 0 || open_input(argv[arg + 1], &ib) != 0)
        return 1;
    if (ia.format != ib.format || ia.width != ib.width || ia.height != ib.height || ia.depth != ib.depth ||
        ia.maxval != ib.maxval) {
        fprintf(stderr, "hdrssim: the two files differ in format, size or bit depth\n");
        return 1;
    }

    /* The display, and the reference display for the original constants. */
    if (type < 0)
        type = (ia.format == FMT_PFM) ? TYPE_LUM : HDRSSIM_SDR;
    if (type == TYPE_LUM && ia.format != FMT_PFM) {
        fprintf(stderr, "hdrssim: the display lum needs luminance (PFM files)\n");
        return 1;
    }
    if ((type == HDRSSIM_PQ || type == TYPE_LUM) && (peak >= 0.0 || black >= 0.0)) {
        fprintf(stderr, "hdrssim: the display %s has no peak luminance or black level to set\n", types[type]);
        return 1;
    }
    if (type != HDRSSIM_SDR && gamma >= 0.0) {
        fprintf(stderr, "hdrssim: only the display sdr has a gamma to set\n");
        return 1;
    }
    if (black < 0.0)
        black = 0.0;
    hdrssim_set_sdr(&ref, HDRSSIM_L_REF, 0.0, HDRSSIM_GAMMA_REF);
    err = 0;
    switch (type) {
    case HDRSSIM_SDR:
        err = hdrssim_set_sdr(&disp, peak < 0.0 ? 100.0 : peak, black, gamma < 0.0 ? HDRSSIM_GAMMA_REF : gamma);
        break;
    case HDRSSIM_PQ:
        err = hdrssim_set_pq(&disp);
        break;
    case HDRSSIM_HLG:
        err = hdrssim_set_hlg(&disp, peak < 0.0 ? 1000.0 : peak, black);
        break;
    default:                                /* TYPE_LUM: luminance, encoded for the reference display */
        disp = ref;
        break;
    }
    if (err != 0) {
        fprintf(stderr, "hdrssim: peak luminance, black level or gamma out of range\n");
        return 1;
    }

    /* The range of the code values. It belongs to the encoding of the pixel values, not to the display. */
    code_black = 0.0;
    code_white = 1.0;
    if (ia.format != FMT_PFM) {
        if (range == RANGE_AUTO)
            range = (ia.format == FMT_Y4M && !ia.full) ? RANGE_NARROW : RANGE_FULL;
        if (range == RANGE_NARROW) {
            code_black = 16.0 * (double)(1L << (ia.depth - 8));
            code_white = 235.0 * (double)(1L << (ia.depth - 8));
        } else {
            code_white = (ia.format == FMT_PGM) ? (double)ia.maxval : (double)((1L << ia.depth) - 1);
        }
    }

    /* Memory for the two frames and for one row of a file. */
    count = (unsigned long)ia.width * (unsigned long)ia.height;
    a = (double *)malloc((size_t)count * sizeof(double));
    b = (double *)malloc((size_t)count * sizeof(double));
    buf = (unsigned char *)malloc(4 * (size_t)ia.width);
    if (a == NULL || b == NULL || buf == NULL) {
        fprintf(stderr, "hdrssim: out of memory\n");
        return 1;
    }

    /* The header of the output. */
    switch (type) {
    case HDRSSIM_SDR:
        printf("# display: SDR, peak %g cd/m^2, black level %g cd/m^2, gamma %g\n", disp.peak, disp.black, disp.gamma);
        break;
    case HDRSSIM_PQ:
        printf("# display: PQ (SMPTE ST 2084)\n");
        break;
    case HDRSSIM_HLG:
        printf("# display: HLG, peak %g cd/m^2, black level %g cd/m^2, system gamma %.4f\n", disp.peak, disp.black,
               disp.gamma);
        break;
    default:
        printf("# display: none, luminance encoded for the reference display\n");
        break;
    }
    if (ia.format == FMT_PFM) {
        printf("# input: %d x %d, luminance in cd/m^2\n", ia.width, ia.height);
    } else {
        printf("# input: %d x %d, %d bits, %s range\n", ia.width, ia.height, ia.depth,
               range == RANGE_NARROW ? "narrow" : "full");
    }
    if (type == TYPE_LUM)
        printf("# frame  ssim_luminance\n");
    else
        printf("# frame  ssim_display  ssim_original\n");

    /* The scores of every frame. */
    frames = 0;
    sum1 = 0.0;
    sum2 = 0.0;
    for (;;) {
        na = read_frame(&ia, a, buf);
        nb = read_frame(&ib, b, buf);
        if (na < 0 || nb < 0 || na != nb) {
            fprintf(stderr, "hdrssim: read error or files of different length\n");
            return 1;
        }
        if (na == 0)
            break;
        if (ia.format == FMT_PFM) {
            for (i = 0; i < count; i++) {           /* luminance to the pixel values of the display */
                a[i] = hdrssim_eotf_inverse(&disp, a[i]);
                b[i] = hdrssim_eotf_inverse(&disp, b[i]);
            }
            if (type != TYPE_LUM) {                 /* clip to the range of the display */
                normalise(a, count, 0.0, 1.0);
                normalise(b, count, 0.0, 1.0);
            }
        } else {
            normalise(a, count, code_black, code_white);
            normalise(b, count, code_black, code_white);
        }
        s2 = 0.0;
        err = hdrssim_ssim(a, b, ia.width, ia.height, &disp, &s1, NULL);
        /* the original constants are the constants for the reference display */
        if (err == 0 && type != TYPE_LUM)
            err = hdrssim_ssim(a, b, ia.width, ia.height, &ref, &s2, NULL);
        if (err != 0) {
            fprintf(stderr, "hdrssim: %s\n", err == 1 ? "images below 11 x 11 pixels" : "out of memory");
            return 1;
        }
        if (type == TYPE_LUM)
            printf("%d  %.12f\n", frames, s1);
        else
            printf("%d  %.12f  %.12f\n", frames, s1, s2);
        sum1 += s1;
        sum2 += s2;
        frames++;
    }
    if (frames == 0) {
        fprintf(stderr, "hdrssim: no frames in %s\n", ia.path);
        return 1;
    }

    /* The means of the scores over the frames. */
    if (frames > 1) {
        if (type == TYPE_LUM)
            printf("mean  %.12f\n", sum1 / frames);
        else
            printf("mean  %.12f  %.12f\n", sum1 / frames, sum2 / frames);
    }
    free(a);
    free(b);
    free(buf);
    fclose(ia.f);
    fclose(ib.f);
    return 0;
}
