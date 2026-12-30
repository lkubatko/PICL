/*
 * Double-precision multinomial sampling uses conditional binomial draws, where
 * the double-precision binomial sampling is adapted from NumPy's BTPE and 
 * inversion implementations in numpy/random/src/distributions/distributions.c.
 * Copyright (c) NumPy Developers. See NUMPY_BINOMIAL_LICENSE.md.
 * The underlying BTPE method is due to Kachitvichyanukul and Schmeiser (1988).
 *
 * This file uses PICL's existing ignlgi() state, initialized by setall().
 * It deliberately leaves the legacy float ignbin(), genmul() and ranf() unchanged,
 * and adds ignbin_d(), genmul_d() and ranf_d() for double-precision sampling.
 */
#include "ranlib.h"
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

double ranf_d(void) 
/*
**********************************************************************
     double ranf_d(void) 
                RANDom number generator as a Function
                                with Double precision
     Returns a double-precision random number from a uniform distribution
     over [0, 1) using the current generator ignlgi().
     ignlgi() generates integers in [1, 2147483562], and two outputs 
     make enough digits for a 53-bit double. Reject the incomplete last 
     block to avoid bias when mapping the pair to [0, 2^53).
**********************************************************************
*/
{
    const uint64_t radix = UINT64_C(2147483562);
    const uint64_t grid = UINT64_C(1) << 53;
    const uint64_t range = radix * radix;
    const uint64_t limit = range - range % grid;
    uint64_t raw;
    do {
        raw = (uint64_t)(ignlgi() - 1) * radix + (uint64_t)(ignlgi() - 1);
    } while (raw >= limit);
    return (double)(raw % grid) * 0x1p-53;
}

int ignbin_d(long n, double pp, long *draw)
/*
**********************************************************************
     Previous signature: long ignbin_d_value(long n,double pp)
     int ignbin_d(long n,double pp,long *draw)
                    GENerate BINomial random deviate 
                                with Double precision
     Generates a single random deviate from a binomial distribution whose
     number of trials is N and whose probability of an event in each trial
     is P.
                              Arguments
     n  --> The number of trials in the binomial distribution
            from which a random deviate is to be generated.
     p  --> The probability of an event in each trial of the
            binomial distribution from which a random deviate
            is to be generated.
     draw <-- A random deviate yielding the number of events
                from N independent trials, each of which has
                a probability of event P.
                              Method
     When n*min(p,1-p) <= 30, uses CDF inversion.
     When n*min(p,1-p) > 30, uses BTPE acceptance-rejection.
     BTPE refers to Binomial-Triangle-Parallelogram-Exponential. 
       Reference:
         Kachitvichyanukul, V. and Schmeiser, B. W.
         Binomial Random Variate Generation.
         Communications of the ACM, 31, 2
         (February, 1988) 216.
     BTPEC refers to BTPE and "Combined."  Thus BTPE is the 
       research and BTPEC is the implementation of a complete 
       usable algorithm.
**********************************************************************
     ARGUMENTS
       N : NUMBER OF BERNOULLI TRIALS            (INPUT)
       PP : PROBABILITY OF SUCCESS IN EACH TRIAL (INPUT)
       DRAW : RANDOM VARIATE FROM BINOMIAL(N,PP)  (OUTPUT)
     VARIABLES
       P: MINIMUM OF PP AND 1-PP, USED IN THE GENERATION PHASE OF BTPEC
       Q: 1-P, USED IN THE GENERATION PHASE OF BTPEC
       R: THE RATIO P/Q
       G: CONSTANT USED IN CALCULATION OF PROBABILITY
         ----- Inverse CDF -----
       QN: PROBABILITY OF NO SUCCESS IN N TRIALS
       UPPER: UPPER BOUND FOR INVERSION METHOD
       BOUND: INTEGER UPPER BOUND FOR INVERSION METHOD
       IX:  INTEGER CANDIDATE VALUE
       MASS:  CURRENT PROBABILITY MASS FOR INVERSION METHOD
         ----- BTPE -----
       FM: BINOMIAL MODE (n+1)*p, FROM WHICH M IS CALCULATED
       M:  INTEGER VALUE OF FM, USED IN THE BTPE METHOD
       P1:  BOUNDARY OF THE TRIANGULAR REGION ON THE U PROPOSAL SCALE
       XM:  CENTER OF THE TRIANGULAR REGION
       XL:  LEFT END OF THE TRIANGULAR REGION
       XR:  RIGHT END OF THE TRIANGULAR REGION
       C:  HEIGHT OF THE PARALLELOGRAM REGIONS
       AL:  TEMPORARY VARIABLE USED IN CALCULATION OF XLL AND XLR
       XLL:  RATE FOR THE LEFT EXPONENTIAL TAIL
       XLR:  RATE FOR THE RIGHT EXPONENTIAL TAIL
       P2: BOUNDARY OF THE PARALLELOGRAM REGIONS ON THE U PROPOSAL SCALE
       P3: BOUNDARY OF THE LEFT EXPONENTIAL TAIL ON THE U PROPOSAL SCALE
       P4: BOUNDARY OF THE RIGHT EXPONENTIAL TAIL ON THE U PROPOSAL SCALE
       NPQ:  DOUBLE-PRECISION VALUE OF N*P*Q
       U:  A U(0,P4) RANDOM VARIATE USED TO FIRST CHOOSE ONE OF THE
           FOUR REGIONS.
       V:  A U(0,1) RANDOM NUMBER USED TO CHOOSE A VALUE FROM THE
           REGION CHOSEN BY U OR TRANSFORMED INTO THE VARIATE TO 
           ACCEPT OR REJECT THE CANDIDATE VALUE.
       K:  LONG ABSOLUTE VALUE OF (DRAW - M)
       KD: DOUBLE-PRECISION VALUE OF K
       F:  RATIO OF THE PROBABILITY OF THE PROPOSED COUNT DRAW 
           RELATIVE TO THE PROBABILITY AT THE MODE, WHICH IS USED 
           IN THE ACCEPT/REJECT DECISION.
       CANDIDATE:  DOUBLE-PRECISION CANDIDATE VALUE DRAWN FROM ONE OF
           THE FOUR REGIONS.
       RHO,T:  DOUBLE-PRECISION VALUE USED IN THE ACCEPT/REJECT DECISION
       LOGV:  NATURAL LOGARITHM OF THE ACCEPT/REJECT VARIATE V
       X1,F1, Z, W: TEMPORARY VARIABLES USED IN THE FINAL ACCEPT/REJECT TEST
       X2,F2,Z2,W2: SQUARED VALUES OF THE ABOVE TEMPORARY VARIABLES
       STIR_F,STIR_Z,STIR_X,STIR_W:  TEMPORARY STIRLING CORRECTION TERMS
            USED IN THE FINAL CALCULATION.
       THRESHOLD:  FINAL LOG-SCALE DOUBLE-PRECISION VALUE USED TO DETERMINE
            AGAINST WHICH LOGV IS COMPARED.
**********************************************************************
*/
{
/*
*****SAFETY CHECK AND SETUP
*/
    if (draw == NULL) { /* A missing output address is a caller error. */
        errno = EINVAL;
        return -1;
    }
    /* Previous condition also tested draw == NULL and reported EDOM. */
    if (n < 0 || !isfinite(pp) || pp < 0.0 || pp > 1.0 ||
        (uint64_t)n > UINT64_C(9007199254740991)) {
        errno = EDOM;
        return -1;
    }
    if (n == 0 || pp == 0.0) {
        *draw = 0;
        return 0;
    }
    if (pp == 1.0) {
        *draw = n;
        return 0;
    }
    const double p = fmin(pp, 1.0 - pp);
    const double q = 1.0 - p;
    const double r = p / q;
    const double g = r * ((double)n + 1.0);

    if ((double)n * p <= 30.0) {
/*
********Inverse CDF Method
*/
        const double qn = exp((double)n * log1p(-p)); // Probability of no success in n trials, q^n
        // To limit the number of iterations in the inversion method, we set upper bound to be approximately mean plus
        // 10 standard deviations as a very conservative bound for success counts. We also ensure it does not exceed n.
        const double upper = fmin((double)n,
                                (double)n * p + 10.0 * sqrt((double)n * p * q + 1.0));
        const long bound = (long)upper;
        for (;;) {
            long ix = 0;
            double mass = qn;
            double v = ranf_d();
            while (v > mass) {
                ix++;
                if (ix > bound) break;
                v -= mass;
                mass *= g / (double)ix - r;
            }
            if (ix <= bound) {
                *draw = ix;
                break;
            }
        }
    } else {
/*
********NumPy's BTPE acceptance and rejection method
*/
        const double fm = (double)n * p + p;    
        const long m = (long)floor(fm);         
        const double p1 = floor(2.195 * sqrt((double)n * p * q) - 4.6 * q) + 0.5;
        const double xm = (double)m + 0.5;
        const double xl = xm - p1;
        const double xr = xm + p1;
        const double c = 0.134 + 20.5 / (15.3 + (double)m);
        double al = (fm - xl) / (fm - xl * p);
        const double xll = al * (1.0 + al / 2.0);
        al = (xr - fm) / (xr * q);
        const double xlr = al * (1.0 + al / 2.0);
        const double p2 = p1 * (1.0 + 2.0 * c);
        const double p3 = p2 + c / xll;
        const double p4 = p3 + c / xlr;
        const double npq = (double)n * p * q;
        double candidate;
        long candidate_draw;
        
        for (;;) {
            const double u = ranf_d() * p4;
            double v = ranf_d();
            /*
            TRIANGULAR REGION
            */
            if (u <= p1) {
                candidate = floor(xm - p1 * v + u);
                if (candidate < 0.0 || candidate > (double)n) continue;
                candidate_draw = (long)candidate; 
                break; /* Draw accepted by the triangular region. */
            }
            /*
            PARALLELOGRAM REGION
            */
            if (u <= p2) {
                candidate = xl + (u - p1) / c;
                v = v * c + 1.0 - fabs((double)m - candidate + 0.5) / p1;
                if (v <= 0.0 || v > 1.0) continue;
                if (candidate < 0.0 || candidate > (double)n) continue;
                candidate_draw = (long)floor(candidate); 
            } 
            /*
            LEFT TAIL
            */
            else if (u <= p3) {
                if (v == 0.0) continue;
                candidate = floor(xl + log(v) / xll);
                if (candidate < 0.0 || candidate > (double)n) continue;
                candidate_draw = (long)candidate; 
                v *= (u - p2) * xll;
            } 
            /*
            RIGHT TAIL
            */
            else {
                if (v == 0.0) continue;
                candidate = floor(xr - log(v) / xlr);
                if (candidate < 0.0 || candidate > (double)n) continue;
                candidate_draw = (long)candidate; 
                v *= (u - p3) * xlr;
            }
            /*
            DETERMINE ACCEPTANCE OR REJECTION OF CANDIDATE
            */
            const long k = candidate_draw >= m
                ? candidate_draw - m
                : m - candidate_draw;
            /* Use direct probability ratio for acceptance/rejection if k is small or large. */
            if (k <= 20 || (double)k >= npq / 2.0 - 1.0) { 
                double f = 1.0;
                if (m < candidate_draw) {
                    for (long i = m + 1; i <= candidate_draw; ++i) f *= g / (double)i - r;
                } else if (m > candidate_draw) {
                    for (long i = candidate_draw + 1; i <= m; ++i) f /= g / (double)i - r;
                }
                if (v <= f) break; /* Draw accepted if adjusted v is at most direct probability ratio f. */ 
                continue;
            }
            
            const double kd = (double)k;
            const double rho = kd / npq *
                ((kd * (kd / 3.0 + 0.625) + 0.16666666666666666) / npq + 0.5);
            const double t = -kd * kd / (2.0 * npq);
            const double logv = log(v);
            if (logv < t - rho) break; /* Draw accepted if log(v) is below the quick lower bound. */
            if (logv > t + rho) continue; /* Draw safely rejects if log(v) is above the quick lower bound. */

            const double x1 = (double)candidate_draw + 1.0;
            const double f1 = (double)m + 1.0;
            const double z = (double)n + 1.0 - (double)m;
            const double w = (double)n + 1.0 - (double)candidate_draw;
            const double x2 = x1 * x1, f2 = f1 * f1;
            const double z2 = z * z, w2 = w * w;
            const double stir_f =
                (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / f2) / f2) / f2) / f2)
                / f1 / 166320.0;
            const double stir_z =
                (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / z2) / z2) / z2) / z2)
                / z / 166320.0;
            const double stir_x =
                (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / x2) / x2) / x2) / x2)
                / x1 / 166320.0;
            const double stir_w =
                (13860.0 - (462.0 - (132.0 - (99.0 - 140.0 / w2) / w2) / w2) / w2)
                / w / 166320.0;
            const double threshold =
                xm * log(f1 / x1) + ((double)n - (double)m + 0.5) * log(z / w)
                + ((double)candidate_draw - (double)m) * log(w * p / (x1 * q))
                + stir_f + stir_z - stir_x - stir_w;
            if (logv <= threshold) break; /* Draw accepted if log(v) is at most 
                                            the refined approximation to log(P(X = candidate) / P(X = m)) */
        }
        *draw = candidate_draw;  /* One output write for every accepted BTPE path. */
    }
    if(pp > 0.5) *draw = n - *draw;
    return 0;
}

int genmul_d(long n, const double *weights, long ncat, long *counts)
/*
**********************************************************************
 
     int genmul_d(int n, const double *weight,int ncat,int *ix)
     GENerate an observation from the MULtinomial distribution
                              Arguments with Double precision
     N --> Number of events that will be classified into one of
           the categories 1..NCAT
     WEIGHT --> Vector of nonnegative double weights that need not sum to 1. 
           The probability that an event will be classified into category i
           is WEIGHT(i) / WTOT
     NCAT --> Number of categories.  Length of WEIGHT and COUNTS.
     COUNTS <-- Observation from multinomial distribution.  All COUNTS(i)
            will be nonnegative and their sum will be N.
                              Method
     Algorithm from page 559 of
 
     Devroye, Luc
 
     Non-Uniform Random Variate Generation.  Springer-Verlag,
     New York, 1986.
 
**********************************************************************
*/
{
    if (weights == NULL || counts == NULL) { /* Reject missing inputs. */
        errno = EINVAL;
        return -1;
    }
    if (n < 0 || (uint64_t)n > UINT64_C(9007199254740991) || ncat < 1 ||
        (uintmax_t)ncat >= (uintmax_t)(SIZE_MAX / sizeof(double))) {
        errno = EDOM; /* Match ignbin_d()'s input-domain error convention. */
        return -1;
    }

    double total_weight = 0.0;
    for (long i = 0; i < ncat; ++i) { /* Validate every weight, including the last. */
        if (!isfinite(weights[i]) || weights[i] < 0.0) {
            errno = EDOM;
            return -1;
        }
        total_weight += weights[i];
    }
    if (!isfinite(total_weight)) { /* Raw weights can overflow double when added. */
        errno = ERANGE;
        return -1;
    }
    if (total_weight == 0.0) { /* A zero total cannot define probabilities. */
        errno = EDOM;
        return -1;
    }
    for (long i = 0; i < ncat; ++i) counts[i] = 0;
/*
     Initialize variables
*/
    long remaining_counts = n;
    double remaining_weight = total_weight;
    long draw;
/*
     Generate the observation by conditional binomial draws
*/
    for(long i = 0; i < ncat - 1 ; i++) {
        if (weights[i] == 0.0) continue; /* A zero-weight category stays at zero. */

        if (weights[i] >= remaining_weight) { /* Give all remaining counts to this category. */
            counts[i] = remaining_counts;
            remaining_counts = 0;
            break;
        }
        
        const double prob = weights[i] / remaining_weight;
        if(ignbin_d(remaining_counts, prob, &draw) != 0){
            return -1;
        }
        counts[i] = draw;
        remaining_counts -= draw;
        remaining_weight -= weights[i];
    }
    counts[ncat - 1] = remaining_counts; /* Give all remaining counts to last category. */
/*
     Finished
*/  
    return 0;
}
