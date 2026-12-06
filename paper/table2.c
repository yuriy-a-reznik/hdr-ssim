/*!
 *  \file       table2.c
 *  \brief      Table 2 of the paper, from the SSIM scores of the images of the UPIQ data set.
 *
 *  \details
 *  The paper is
 *
 *      Y. A. Reznik, "The Hidden Gamma in SSIM: Contrasts and Contrast Thresholds behind a Pixel-Value
 *      Metric", IS&T Electronic Imaging, 2027.
 *
 *  The program reads two text files, upiq_sdr.txt and upiq_hdr.txt. A file has one line for every distorted
 *  image of the SDR sets or of the HDR sets of UPIQ. The line has the data set, the identifier of the image,
 *  its subjective score in just-objectionable differences (JOD), and its SSIM scores. Lines that begin with
 *  the character # are comments, and the first of the other lines names the columns.
 *
 *  SSIM is the product of a mean factor and a variance factor. The constants of the rule are the constants
 *  that the paper sets for the display of a data set, by its formulas (17) and (18). The program prints:
 *
 *      1. Table 2 of the paper: the Spearman rank correlation of every score with the subjective scores,
 *         for each data set and for the two sets of each dynamic range pooled, and the root-mean-square
 *         error on the JOD scale after a four-parameter logistic fit for the pooled sets
 *      2. the rank correlations on the pooled HDR sets with the mean factor switched off, as quoted in
 *         Section 5 of the paper
 *      3. the gains of the constants of the rule on the pooled HDR sets, on PQ values and on HLG values,
 *         with their 95 percent confidence intervals. A gain is the rank correlation with the constants
 *         of the rule minus the rank correlation with the original constants. The intervals are found by
 *         resampling the images with replacement.
 *
 *  Usage:
 *
 *      table2 upiq_sdr.txt upiq_hdr.txt
 *
 *  The program exits with status 0 on success and with status 1 if a file cannot be read.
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
#include <math.h>

/* ********************************************************************************************** */
/*  Constants and types                                                                           */
/* ********************************************************************************************** */

/*! \brief Number of scores of an image of the SDR sets. */
#define SDR_SCORES 5
/*! \brief Number of scores of an image of the HDR sets. */
#define HDR_SCORES 14
/*! \brief Number of scores of an image of the HDR sets that are rows of Table 2: its first scores. */
#define HDR_ROWS 9
/*! \brief Largest number of scores of an image. */
#define MAX_SCORES 14
/*! \brief Longest name of a data set, with its terminating zero. */
#define NAME_LEN 16
/*! \brief Longest line of a file of scores, with its terminating zero. */
#define LINE_LEN 1024
/*! \brief Number of resamplings behind a confidence interval. */
#define RESAMPLINGS 2000

/*! \brief The scores of the images of one file. */
typedef struct image_scores {
    int     n;                      /*!< Number of images. */
    int     ncol;                   /*!< Number of scores of an image. */
    char  (*set)[NAME_LEN];         /*!< Data set of every image. */
    double *jod;                    /*!< Subjective score of every image, in JOD. */
    double *score[MAX_SCORES];      /*!< The scores of every image, one array for each column of scores. */
} image_scores;

/*! \brief A value with its position, for sorting. */
typedef struct item {
    double v;                       /*!< Value. */
    int    i;                       /*!< Position of the value before sorting. */
} item;

/*! \brief Names of the scores of upiq_sdr.txt, in the order of the file. They are the rows of the SDR part
           of Table 2. */
static const char *sdr_rows[SDR_SCORES] = {
    "SSIM on 8-bit luma, original constants",
    "SSIM on 8-bit luma, constants of the rule",
    "SSIM on luminance encoded for the reference display",
    "SSIM on PU21 values, original constants",
    "SSIM on 8-bit luma, K2 = 0.06"
};

/*! \brief Names of the scores of upiq_hdr.txt, in the order of the file. The first HDR_ROWS are the rows of
           the HDR part of Table 2. The others are the scores without the mean factor that Section 5 of the
           paper quotes. */
static const char *hdr_rows[HDR_SCORES] = {
    "SSIM on PQ values, original constants",
    "SSIM on PQ values, constants of the rule",
    "SSIM on HLG values, original constants",
    "SSIM on HLG values, constants of the rule",
    "SSIM on luminance encoded for the reference display",
    "SSIM on PU21 values, original constants",
    "SSIM on PQ values, K2 = 0.005, no mean factor",
    "SSIM on HLG values, K2 = 0.0075, no mean factor",
    "SSIM on PU21 values, K2 = 0.015, no mean factor",
    "SSIM on PQ values, constants of the rule",
    "SSIM on HLG values, constants of the rule",
    "SSIM on luminance encoded for the reference display",
    "SSIM on PQ values, original constants",
    "SSIM on HLG values, original constants"
};

/*! \brief State of the random number generator. */
static unsigned long rng_state = 2027UL;

/* ********************************************************************************************** */
/*  Reading the scores                                                                            */
/* ********************************************************************************************** */

/*!
 *  \brief Release the arrays of a set of scores.
 *
 *  \param[in,out]  s  Scores. Its pointers are set to zero.
 */
static void free_scores(image_scores *s)
{
    int j;
    free(s->set);
    free(s->jod);
    s->set = 0;
    s->jod = 0;
    for (j = 0; j < MAX_SCORES; j++) {
        free(s->score[j]);
        s->score[j] = 0;
    }
    s->n = 0;
}

/*!
 *  \brief Read a file of scores.
 *
 *  \details
 *  Every line of data has the name of the data set, the identifier of the image, the subjective score and
 *  ncol scores, separated by spaces. Comments, empty lines and the line that names the columns are skipped.
 *
 *  \param[in]   path  Name of the file.
 *  \param[in]   ncol  Number of scores of an image.
 *  \param[out]  s     Scores read.
 *  \return 0 on success, 1 if the file cannot be read or has a line of another form.
 */
static int read_scores(const char *path, int ncol, image_scores *s)
{
    FILE *f;
    char line[LINE_LEN];
    char *tok, *end;
    int j, n, row, header;

    s->n = 0;
    s->ncol = ncol;
    s->set = 0;
    s->jod = 0;
    for (j = 0; j < MAX_SCORES; j++)
        s->score[j] = 0;
    f = fopen(path, "r");
    if (!f) {
        fprintf(stderr, "table2: cannot open %s\n", path);
        return 1;
    }
    /* first pass: count the lines of data */
    n = 0;
    header = 1;
    while (fgets(line, LINE_LEN, f)) {
        if (line[0] == '#' || line[strspn(line, " \t\r\n")] == 0)
            continue;
        if (header) {
            header = 0;
            continue;
        }
        n++;
    }
    if (n < 3) {
        fprintf(stderr, "table2: no scores in %s\n", path);
        fclose(f);
        return 1;
    }
    s->set = (char (*)[NAME_LEN]) malloc((size_t) n * sizeof(*s->set));
    s->jod = (double *) malloc((size_t) n * sizeof(double));
    for (j = 0; j < ncol; j++)
        s->score[j] = (double *) malloc((size_t) n * sizeof(double));
    if (!s->set || !s->jod || !s->score[ncol - 1]) {
        fprintf(stderr, "table2: out of memory\n");
        fclose(f);
        free_scores(s);
        return 1;
    }
    /* second pass: read them */
    rewind(f);
    row = 0;
    header = 1;
    while (fgets(line, LINE_LEN, f)) {
        if (line[0] == '#' || line[strspn(line, " \t\r\n")] == 0)
            continue;
        if (header) {
            header = 0;
            continue;
        }
        tok = strtok(line, " \t\r\n");                      /* data set */
        if (!tok || strlen(tok) >= NAME_LEN)
            break;
        strcpy(s->set[row], tok);
        tok = strtok(0, " \t\r\n");                         /* identifier of the image */
        if (!tok)
            break;
        tok = strtok(0, " \t\r\n");                         /* subjective score */
        if (!tok)
            break;
        s->jod[row] = strtod(tok, &end);
        if (*end)
            break;
        for (j = 0; j < ncol; j++) {
            tok = strtok(0, " \t\r\n");
            if (!tok)
                break;
            s->score[j][row] = strtod(tok, &end);
            if (*end)
                break;
        }
        if (j < ncol || strtok(0, " \t\r\n"))               /* too few scores, or too many */
            break;
        row++;
    }
    fclose(f);
    if (row != n) {
        fprintf(stderr, "table2: line %d of the scores of %s is not of the expected form\n", row + 1, path);
        free_scores(s);
        return 1;
    }
    s->n = n;
    return 0;
}

/*!
 *  \brief Copy the scores of the images of one data set, or of all images.
 *
 *  \param[in]   s    Scores.
 *  \param[in]   col  Column of the scores to copy.
 *  \param[in]   set  Name of the data set, or 0 for all images.
 *  \param[out]  x    Scores of the selected images.
 *  \param[out]  y    Subjective scores of the selected images.
 *  \return Number of images selected.
 */
static int select_set(const image_scores *s, int col, const char *set, double *x, double *y)
{
    int i, m;
    m = 0;
    for (i = 0; i < s->n; i++) {
        if (!set || strcmp(s->set[i], set) == 0) {
            x[m] = s->score[col][i];
            y[m] = s->jod[i];
            m++;
        }
    }
    return m;
}

/* ********************************************************************************************** */
/*  Rank correlation                                                                              */
/* ********************************************************************************************** */

/*!
 *  \brief Compare two items by value, for qsort().
 *
 *  \param[in]  a  First item.
 *  \param[in]  b  Second item.
 *  \return -1, 0 or 1 as the value of the first item is below, equal to or above that of the second.
 */
static int compare_items(const void *a, const void *b)
{
    double u, v;
    u = ((const item *) a)->v;
    v = ((const item *) b)->v;
    return (u > v) - (u < v);
}

/*!
 *  \brief Compute the ranks of the values of an array. Equal values get the average of their ranks.
 *
 *  \param[in]   x     Values.
 *  \param[in]   n     Number of values.
 *  \param[out]  r     Ranks, from 1 to n.
 *  \param[out]  work  Working array of n items.
 */
static void ranks(const double *x, int n, double *r, item *work)
{
    int i, j, k;
    double avg;

    for (i = 0; i < n; i++) {
        work[i].v = x[i];
        work[i].i = i;
    }
    qsort(work, (size_t) n, sizeof(item), compare_items);
    i = 0;
    while (i < n) {
        j = i;
        while (j + 1 < n && work[j + 1].v == work[i].v)
            j++;
        avg = 0.5 * (double) (i + j) + 1.0;
        for (k = i; k <= j; k++)
            r[work[k].i] = avg;
        i = j + 1;
    }
}

/*!
 *  \brief Compute the linear correlation coefficient of two arrays.
 *
 *  \param[in]  x  First array.
 *  \param[in]  y  Second array.
 *  \param[in]  n  Number of values of each array.
 *  \return The correlation coefficient, or 0 if one of the arrays is constant.
 */
static double correlation(const double *x, const double *y, int n)
{
    double mx, my, sxx, syy, sxy, dx, dy;
    int i;

    mx = 0.0;
    my = 0.0;
    for (i = 0; i < n; i++) {
        mx += x[i];
        my += y[i];
    }
    mx /= (double) n;
    my /= (double) n;
    sxx = 0.0;
    syy = 0.0;
    sxy = 0.0;
    for (i = 0; i < n; i++) {
        dx = x[i] - mx;
        dy = y[i] - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if (sxx <= 0.0 || syy <= 0.0)
        return 0.0;
    return sxy / sqrt(sxx * syy);
}

/*!
 *  \brief Compute the Spearman rank correlation of two arrays: the linear correlation of their ranks.
 *
 *  \param[in]  x  First array.
 *  \param[in]  y  Second array.
 *  \param[in]  n  Number of values of each array.
 *  \return The rank correlation, or 0 if the working arrays cannot be allocated.
 */
static double rank_correlation(const double *x, const double *y, int n)
{
    double *rx, *ry, c;
    item *work;

    rx = (double *) malloc((size_t) n * sizeof(double));
    ry = (double *) malloc((size_t) n * sizeof(double));
    work = (item *) malloc((size_t) n * sizeof(item));
    c = 0.0;
    if (rx && ry && work) {
        ranks(x, n, rx, work);
        ranks(y, n, ry, work);
        c = correlation(rx, ry, n);
    }
    free(rx);
    free(ry);
    free(work);
    return c;
}

/* ********************************************************************************************** */
/*  Logistic fit                                                                                  */
/* ********************************************************************************************** */

/*!
 *  \brief Evaluate the four-parameter logistic function.
 *
 *  \details
 *  The function is
 *
 *      g(x) = p[0] / (1 + exp(-(x - p[2]) / p[1])) + p[3].
 *
 *  \param[in]  x  Argument.
 *  \param[in]  p  The four parameters.
 *  \return The value g(x).
 */
static double logistic(double x, const double *p)
{
    return p[0] / (1.0 + exp(-(x - p[2]) / p[1])) + p[3];
}

/*!
 *  \brief Compute the sum of the squared differences between the subjective scores and a logistic function
 *         of the scores.
 *
 *  \param[in]  x  Scores.
 *  \param[in]  y  Subjective scores.
 *  \param[in]  n  Number of images.
 *  \param[in]  p  The four parameters of the logistic function.
 *  \return The sum of squares.
 */
static double sum_of_squares(const double *x, const double *y, int n, const double *p)
{
    double s, d;
    int i;
    s = 0.0;
    for (i = 0; i < n; i++) {
        d = y[i] - logistic(x[i], p);
        s += d * d;
    }
    return s;
}

/*!
 *  \brief Solve a system of four linear equations by Gaussian elimination with partial pivoting.
 *
 *  \param[in,out]  a  Matrix of the system. It is overwritten.
 *  \param[in,out]  b  Right side on entry, solution on return.
 *  \return 0 on success, 1 if the matrix is singular.
 */
static int solve4(double a[4][4], double b[4])
{
    int i, j, k, piv;
    double t;

    for (k = 0; k < 4; k++) {
        piv = k;
        for (i = k + 1; i < 4; i++) {
            if (fabs(a[i][k]) > fabs(a[piv][k]))
                piv = i;
        }
        if (a[piv][k] == 0.0)
            return 1;
        if (piv != k) {
            for (j = 0; j < 4; j++) {
                t = a[k][j];
                a[k][j] = a[piv][j];
                a[piv][j] = t;
            }
            t = b[k];
            b[k] = b[piv];
            b[piv] = t;
        }
        for (i = k + 1; i < 4; i++) {
            t = a[i][k] / a[k][k];
            for (j = k; j < 4; j++)
                a[i][j] -= t * a[k][j];
            b[i] -= t * b[k];
        }
    }
    for (k = 3; k >= 0; k--) {
        t = b[k];
        for (j = k + 1; j < 4; j++)
            t -= a[k][j] * b[j];
        b[k] = t / a[k][k];
    }
    return 0;
}

/*!
 *  \brief Fit a four-parameter logistic function of the scores to the subjective scores and return the
 *         root-mean-square error of the fit.
 *
 *  \details
 *  The fit is by least squares, with the method of Levenberg and Marquardt. The four parameters of the
 *  function logistic() start from the range of the subjective scores, half the standard deviation of the
 *  scores, the mean of the scores and the smallest subjective score. The iteration stops when five steps
 *  in a row lower the sum of squares by less than one part in 1e13, when no step lowers it, or after 2000
 *  steps.
 *
 *  \param[in]  x  Scores.
 *  \param[in]  y  Subjective scores.
 *  \param[in]  n  Number of images.
 *  \return The root-mean-square error, in the units of the subjective scores.
 */
static double logistic_rmse(const double *x, const double *y, int n)
{
    double p[4], q[4], g[4], d[4], a[4][4], m[4][4];
    double ymin, ymax, mean, var, lambda, s, t, e, z, w, r, small;
    int i, j, k, it, quiet;

    ymin = y[0];
    ymax = y[0];
    mean = 0.0;
    for (i = 0; i < n; i++) {
        if (y[i] < ymin)
            ymin = y[i];
        if (y[i] > ymax)
            ymax = y[i];
        mean += x[i];
    }
    mean /= (double) n;
    var = 0.0;
    for (i = 0; i < n; i++)
        var += (x[i] - mean) * (x[i] - mean);
    var /= (double) n;
    p[0] = ymax - ymin;
    p[1] = 0.5 * (sqrt(var) + 1e-9);
    p[2] = mean;
    p[3] = ymin;

    s = sum_of_squares(x, y, n, p);
    lambda = 1e-3;
    quiet = 0;
    for (it = 0; it < 2000 && quiet < 5; it++) {
        /* normal equations of the linearised problem */
        for (j = 0; j < 4; j++) {
            g[j] = 0.0;
            for (k = 0; k < 4; k++)
                a[j][k] = 0.0;
        }
        for (i = 0; i < n; i++) {
            z = (x[i] - p[2]) / p[1];
            e = 1.0 / (1.0 + exp(-z));
            w = p[0] * e * (1.0 - e);
            d[0] = e;
            d[1] = -w * z / p[1];
            d[2] = -w / p[1];
            d[3] = 1.0;
            r = y[i] - (p[0] * e + p[3]);
            for (j = 0; j < 4; j++) {
                g[j] += d[j] * r;
                for (k = 0; k < 4; k++)
                    a[j][k] += d[j] * d[k];
            }
        }
        /* damped step: raise the damping until the sum of squares falls */
        small = 1.0;
        for (;;) {
            for (j = 0; j < 4; j++) {
                d[j] = g[j];
                for (k = 0; k < 4; k++)
                    m[j][k] = a[j][k];
                m[j][j] += lambda * a[j][j];
            }
            t = s;
            if (solve4(m, d) == 0) {
                for (j = 0; j < 4; j++)
                    q[j] = p[j] + d[j];
                t = sum_of_squares(x, y, n, q);
            }
            if (t < s) {
                small = (s - t) / s;
                for (j = 0; j < 4; j++)
                    p[j] = q[j];
                s = t;
                lambda *= 0.1;
                if (lambda < 1e-12)
                    lambda = 1e-12;
                break;
            }
            lambda *= 10.0;
            if (lambda > 1e12) {
                small = 0.0;
                quiet = 5;
                break;
            }
        }
        if (small < 1e-13)
            quiet++;
        else
            quiet = 0;
    }
    return sqrt(s / (double) n);
}

/* ********************************************************************************************** */
/*  Confidence interval by resampling                                                             */
/* ********************************************************************************************** */

/*!
 *  \brief Draw a random integer from 0 to n - 1.
 *
 *  \details
 *  The generator is the 32-bit shift-register generator of Marsaglia with the shifts 13, 17 and 5. It
 *  gives the same numbers on every machine.
 *
 *  \param[in]  n  Number of values to draw from.
 *  \return The integer drawn.
 */
static int random_index(int n)
{
    rng_state ^= (rng_state << 13) & 0xFFFFFFFFUL;
    rng_state ^= rng_state >> 17;
    rng_state ^= (rng_state << 5) & 0xFFFFFFFFUL;
    return (int) ((double) rng_state / 4294967296.0 * (double) n);
}

/*!
 *  \brief Compare two numbers, for qsort().
 *
 *  \param[in]  a  First number.
 *  \param[in]  b  Second number.
 *  \return -1, 0 or 1 as the first number is below, equal to or above the second.
 */
static int compare_doubles(const void *a, const void *b)
{
    double u, v;
    u = *(const double *) a;
    v = *(const double *) b;
    return (u > v) - (u < v);
}

/*!
 *  \brief Compute the difference of the rank correlations of two scores and its 95 percent confidence
 *         interval.
 *
 *  \details
 *  The images are drawn again at random, with replacement, RESAMPLINGS times, and the difference is
 *  computed for every draw. The interval holds the central 95 percent of these differences.
 *
 *  \param[in]   s     Scores.
 *  \param[in]   a     Column of the first score.
 *  \param[in]   b     Column of the second score.
 *  \param[out]  low   Lower end of the interval.
 *  \param[out]  high  Upper end of the interval.
 *  \return The difference: the rank correlation of the first score minus that of the second.
 */
static double gain_with_interval(const image_scores *s, int a, int b, double *low, double *high)
{
    double *xa, *xb, *y, *d, h, gain;
    int i, k, n, r;

    n = s->n;
    *low = 0.0;
    *high = 0.0;
    gain = rank_correlation(s->score[a], s->jod, n) - rank_correlation(s->score[b], s->jod, n);
    xa = (double *) malloc((size_t) n * sizeof(double));
    xb = (double *) malloc((size_t) n * sizeof(double));
    y = (double *) malloc((size_t) n * sizeof(double));
    d = (double *) malloc((size_t) RESAMPLINGS * sizeof(double));
    if (xa && xb && y && d) {
        for (r = 0; r < RESAMPLINGS; r++) {
            for (i = 0; i < n; i++) {
                k = random_index(n);
                xa[i] = s->score[a][k];
                xb[i] = s->score[b][k];
                y[i] = s->jod[k];
            }
            d[r] = rank_correlation(xa, y, n) - rank_correlation(xb, y, n);
        }
        qsort(d, (size_t) RESAMPLINGS, sizeof(double), compare_doubles);
        h = 0.025 * (double) (RESAMPLINGS - 1);
        k = (int) h;
        *low = d[k] + (h - (double) k) * (d[k + 1] - d[k]);
        h = 0.975 * (double) (RESAMPLINGS - 1);
        k = (int) h;
        *high = d[k] + (h - (double) k) * (d[k + 1] - d[k]);
    }
    free(xa);
    free(xb);
    free(y);
    free(d);
    return gain;
}

/* ********************************************************************************************** */
/*  Main program                                                                                  */
/* ********************************************************************************************** */

/*!
 *  \brief Print one part of Table 2: one line for each of its scores.
 *
 *  \details
 *  A line has the name of the score, its rank correlation with the subjective scores on the first data set,
 *  on the second data set and on the two sets pooled, and the root-mean-square error of the logistic fit on
 *  the pooled sets.
 *
 *  \param[in]  s      Scores.
 *  \param[in]  rows   Names of the rows.
 *  \param[in]  nrows  Number of rows.
 *  \param[in]  set1   Name of the first data set.
 *  \param[in]  set2   Name of the second data set.
 *  \return 0 on success, 1 if the working arrays cannot be allocated.
 */
static int print_part(const image_scores *s, const char **rows, int nrows, const char *set1, const char *set2)
{
    double *x, *y, c1, c2, c, e;
    int j, m;

    x = (double *) malloc((size_t) s->n * sizeof(double));
    y = (double *) malloc((size_t) s->n * sizeof(double));
    if (!x || !y) {
        free(x);
        free(y);
        return 1;
    }
    for (j = 0; j < nrows; j++) {
        m = select_set(s, j, set1, x, y);
        c1 = rank_correlation(x, y, m);
        m = select_set(s, j, set2, x, y);
        c2 = rank_correlation(x, y, m);
        m = select_set(s, j, 0, x, y);
        c = rank_correlation(x, y, m);
        e = logistic_rmse(x, y, m);
        printf("%-56s %.3f   %.3f   %.3f   %.3f\n", rows[j], c1, c2, c, e);
    }
    free(x);
    free(y);
    return 0;
}

/*!
 *  \brief Main program: read the two files of scores and print Table 2 and the numbers quoted with it.
 *
 *  \param[in]  argc  Number of arguments.
 *  \param[in]  argv  Arguments: the file of the SDR sets and the file of the HDR sets.
 *  \return 0 on success, 1 on error.
 */
int main(int argc, char **argv)
{
    image_scores sdr, hdr;
    double gain, low, high;
    int j, failed;

    if (argc != 3) {
        fprintf(stderr, "usage: table2 upiq_sdr.txt upiq_hdr.txt\n");
        return 1;
    }
    if (read_scores(argv[1], SDR_SCORES, &sdr))
        return 1;
    if (read_scores(argv[2], HDR_SCORES, &hdr)) {
        free_scores(&sdr);
        return 1;
    }

    printf("Table 2.  Spearman rank correlation with the subjective scores of UPIQ, and RMSE on the JOD scale for the pooled sets\n");
    printf("\n%-56s %s\n", "SDR sets", "TID2013  LIVE   pooled   RMSE");
    failed = print_part(&sdr, sdr_rows, SDR_SCORES, "tid2013", "live");
    printf("\n%-56s %s\n", "HDR sets", "Narwaria Korsh. pooled   RMSE");
    failed |= print_part(&hdr, hdr_rows, HDR_ROWS, "narwaria", "korshunov");

    printf("\nRank correlation on the pooled HDR sets with the mean factor switched off (Section 5 of the paper)\n");
    for (j = HDR_ROWS; j < HDR_SCORES; j++)
        printf("%-56s %.3f\n", hdr_rows[j], rank_correlation(hdr.score[j], hdr.jod, hdr.n));

    printf("\nGain of the constants of the rule on the pooled HDR sets, with its 95 percent confidence interval\n");
    printf("(%d resamplings of the images, with replacement)\n", RESAMPLINGS);
    gain = gain_with_interval(&hdr, 1, 0, &low, &high);
    printf("%-56s %.3f   from %.3f to %.3f\n", "on PQ values", gain, low, high);
    gain = gain_with_interval(&hdr, 3, 2, &low, &high);
    printf("%-56s %.3f   from %.3f to %.3f\n", "on HLG values", gain, low, high);

    free_scores(&sdr);
    free_scores(&hdr);
    return failed ? 1 : 0;
}
