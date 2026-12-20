/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_stat.h
 * \brief statistics.
 * \author Zhidao
 */

#ifndef __ZM_STAT_H__
#define __ZM_STAT_H__

#include <zm/zm_misc.h>

__BEGIN_DECLS

/* ********************************************************** */
/*! \defgroup stat statistics.
 * \{ *//* ************************************************** */

/* basic distribution functions */

/*! \brief constant coefficient for normal distribution.
 */
#define zND 0.398942280401433

/*! \brief normal distribution function.
 *
 * zNormalDistrib() calculates normal distribution defined
 * by mean \a mu and variance \a sigma as:
 *  1/(sqrt(2*zPI)*\a sigma)*exp( -0.5*((\a x-\a mu)/\a sigma)^2 ).
 * In this destribution, E(x) = \a mu and V(x) = \a sigma^2.
 */
__ZM_EXPORT double zNormalDistrib(double x, double mu, double sigma);

/*! \brief normal cumulative distribution function.
 *
 * zNormalCumDistrib() calculates cumulative distribution of a
 * normal distribution with mean \a mu and variance \a sigma.
 */
__ZM_EXPORT double zNormalCumDistrib(double x, double mu, double sigma);

/*! \brief Poisson's distribution function.
 *
 * zPoissonDistrib() calculates Poisson's distribution
 * defined by \a lambda as:
 *  exp(-\a lambda)*\a lambda^\a x/\a x!.
 */
__ZM_EXPORT double zPoissonDistrib(int x, double lambda);

/*! \brief binomial distribution function.
 *
 * zBinDistrib() calculates binomial distribution defined by \a n
 * and \a p as:
 *  \a n_C_\a x*\a p^\a x*(1-\a p)^(\a n-\a x).
 */
__ZM_EXPORT double zBinDistrib(int x, int n, double p);

/*! \brief chi-squared distribution.
 *
 * zChi2Distrib() calculates chi-squared distribution defined by
 * \a x and \a k, where \a x is the chi-squared value and \a k is
 * the degree.
 */
__ZM_EXPORT double zChi2Distrib(double x, int k);

/*! \brief chi-squared cumulative distribution.
 *
 * zChi2CumDistrib() calculates chi-squared cumulative distribution
 * defined by \a x and \a k, where \a x is the chi-squared value and
 * \a k is the degree.
 */
__ZM_EXPORT double zChi2CumDistrib(double x, int k);

/*! \} */

#include <zm/zm_stat_histogram.h>

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace statistics {
inline double normalDistrib(double x, double mu, double sigma){ return zNormalDistrib( x, mu, sigma ); }
inline double normalCumDistrib(double x, double mu, double sigma){ return zNormalCumDistrib( x, mu, sigma ); }
inline double poissonDistrib(int x, double lambda){ return zPoissonDistrib( x, lambda ); }
inline double binDistrib(int x, int n, double p){ return zBinDistrib( x, n, p ); }
inline double chi2Distrib(double x, int k){ return zChi2Distrib( x, k ); }
inline double chi2CumDistrib(double x, int k){ return zChi2CumDistrib( x, k ); }
} } /* namespace zm::statistics */
#endif /* __cplusplus */

#endif /* __ZM_STAT_H__ */
