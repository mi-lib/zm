/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_sf_erf.h
 * \brief Gauss's error function.
 * \author Zhidao
 */

#ifndef __ZM_SF_ERF_H__
#define __ZM_SF_ERF_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* ********************************************************** */
/*! \defgroup sf special functions.
 * \{ *//* ************************************************** */

/*! \brief error function approximated by Taylor series.
 *
 * zErfN() is an approximation of Gauss's error function, which is defined by the integral of
 * 2/sqrt(pi) exp(-t^2) about t from minus infinity to \a x. The approximation is done by
 * Taylor series expantion up to \a n th term.
 */
__ZM_EXPORT double zErfN(double x, int n);

/*! \brief error function.
 *
 * zErf() is Gauss's error function, which is defined by the integral of 2/sqrt(pi) exp(-t^2) about t
 * from minus infinity to \a x. It is equivalent with zErfN( x, ZM_ERF_DEFAULT_ORDER ).
 */
#define ZM_ERF_DEFAULT_ORDER 35
#define zErf(x) zErfN( x, ZM_ERF_DEFAULT_ORDER )

/*! \brief cumulative distribution function.
 *
 * zCDF() represents the cumulative distribution function, which is directly defined by Gauss's
 * error function (erf).
 */
#define zCDF(x) ( 0.5 * ( 1.0 + zErf( 0.5*x*sqrt(2.0) ) ) )

/*! \} */

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace sf {
inline double erf(double x, int n){ return zErfN( x, n ); }
inline double erf(double x){ return zErf( x ); }
inline double cdf(double x){ return zCDF( x ); }
} } /* namespace zm::sf */
#endif /* __cplusplus */

#endif /* __ZM_SF_ERF_H__ */
