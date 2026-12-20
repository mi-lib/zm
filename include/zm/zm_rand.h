/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_rand.h
 * \brief random number generator.
 *
 * The implementation of Mersenne twister proposed by M. Matsumoto and T. Nishimura (1995)
 * is a simple rearrangement of the code written by Mr. Isaku Wada. The original sources
 * zmtrand.{h,c} are available at:
 *  http://isaku-wada.my.coocan.jp/rand/rand2.html
 * \author Zhidao
 */

#ifndef __ZM_RAND_H__
#define __ZM_RAND_H__

#include <zm/zm_misc.h>

__BEGIN_DECLS

/* ********************************************************** */
/*! \defgroup rand random number generator with Mersenne twister.
 * \{ *//* ************************************************** */

/* ********************************************************** */
/* a variety of random distributions
 * ********************************************************** */

/* gamma distribution family */

/*! \brief a random number yielded from gamma distribution. */
__ZM_EXPORT double zRandGamma(zRandMT *mt, double a);
/*! \brief a random number yielded from Chi squared distribution. */
__ZM_EXPORT double zRandChiSqr(zRandMT *mt, double nu);
/*! \brief a random number yielded from beta distribution. */
__ZM_EXPORT double zRandBeta(zRandMT *mt, double a, double b);
/*! \brief a random number yielded from F distribution. */
__ZM_EXPORT double zRandFD(zRandMT *mt, double a, double b);

/* normal distribution family */

/*! \brief a random number yielded from normal distribution based on Box-Muller's method. */
__ZM_EXPORT double zRandND0(zRandMT *mt);
/*! \brief a random number yielded from normal distribution based on Box-Muller's method.
 *
 * zRandND() returns a randomly generated value in accordance with
 * the normal distribution with the mean \a mu and the variance \a sigma
 * based on Box-Muller's method.
 */
__ZM_EXPORT double zRandND(zRandMT *mt, double mu, double sigma);
/*! \brief a random number yielded from t distribution. */
__ZM_EXPORT double zRandT(zRandMT *mt, double n);

/* continuous distribution */

/*! \brief a random number yielded from exponential distribution
 * with unit meanvalue. */
__ZM_EXPORT double zRandExp(zRandMT *mt);
/*! \brief a random number yielded from logistic distribution. */
__ZM_EXPORT double zRandLog(zRandMT *mt);
/*! \brief a random number yielded from power distribution. */
__ZM_EXPORT double zRandPower(zRandMT *mt, double n);
/*! \brief a random number yielded from triangle distribution. */
__ZM_EXPORT double zRandTri(zRandMT *mt);
/*! \brief a random number yielded from Cauchy's distribution. */
__ZM_EXPORT double zRandCauchy(zRandMT *mt);
/*! \brief a random number yielded from Weibull distribution. */
__ZM_EXPORT double zRandWeibull(zRandMT *mt, double alpha);

/* discrete distribution */

/*! \brief a random number yielded from binomial distribution. */
__ZM_EXPORT int zRandBinom(zRandMT *mt, int n, double p);
/*! \brief a random number yielded from two-variable binomial
 * distribution with relation. */
__ZM_EXPORT void zRandBinom2(zRandMT *mt, double r, double *x, double *y);
/*! \brief a random number yielded from Poisson's distribution. */
__ZM_EXPORT int zRandPoisson(zRandMT *mt, double lambda);
/*! \brief a random number yielded from geometric distribution. */
__ZM_EXPORT int zRandGeo(zRandMT *mt, double p);

/*! \} */

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace rnd {
inline double gamma(zRandMT *mt, double a){ return zRandGamma( mt, a ); }
inline double chiSqr(zRandMT *mt, double nu){ return zRandChiSqr( mt, nu ); }
inline double beta(zRandMT *mt, double a, double b){ return zRandBeta( mt, a, b ); }
inline double fd(zRandMT *mt, double a, double b){ return zRandFD( mt, a, b ); }
inline double nd(zRandMT *mt){ return zRandND0( mt ); }
inline double nd(zRandMT *mt, double mu, double sigma){ return zRandND( mt, mu, sigma ); }
inline double t(zRandMT *mt, double n){ return zRandT( mt, n ); }
inline double exp(zRandMT *mt){ return zRandExp( mt ); }
inline double log(zRandMT *mt){ return zRandLog( mt ); }
inline double power(zRandMT *mt, double n){ return zRandPower( mt, n ); }
inline double tri(zRandMT *mt){ return zRandTri( mt ); }
inline double cauchy(zRandMT *mt){ return zRandCauchy( mt ); }
inline double weibull(zRandMT *mt, double alpha){ return zRandWeibull( mt, alpha ); }
inline int binom(zRandMT *mt, int n, double p){ return zRandBinom( mt, n, p ); }
inline void binom2(zRandMT *mt, double r, double *x, double *y){ zRandBinom2( mt, r, x, y ); }
inline int poisson(zRandMT *mt, double lambda){ return zRandPoisson( mt, lambda ); }
inline int geo(zRandMT *mt, double p){ return zRandGeo( mt, p ); }
} } /* namespace zm::rnd */
#endif /* __cplusplus */

#endif /* __ZM_RAND_H__ */
