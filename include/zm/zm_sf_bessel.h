/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_sf_bessel.h
 * \brief Bessel functions of integer order.
 *
 * This implementation of the Bessel function family is
 * a rearrangement of the code written by Mr. Takuya Ooura,
 * conforming to his redistribution policy.
 * The original sources are available at:
 *  http://www.kurims.kyoto-u.ac.jp/~ooura/bessel-j.html
 * \author Zhidao
 */

#ifndef __ZM_SF_BESSEL_H__
#define __ZM_SF_BESSEL_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* ********************************************************** */
/*! \ingroup sf
 * \{ *//* ************************************************** */

/*! \brief the first kind of the zero-order Bessel function. */
__ZM_EXPORT double zBesselJ0(double x);

/*! \brief the first kind of the first-order Bessel function. */
__ZM_EXPORT double zBesselJ1(double x);

/*! \brief the first kind of n-order Bessel function.
 * \a n is an integer index. */
__ZM_EXPORT double zBesselJ(int n, double x);

/*! \brief the second kind of the zero-order Bessel function.
 * \note
 * From the definition, it is undefined for non-positive \a x.
 */
__ZM_EXPORT double zBesselY0(double x);

/*! \brief the second kind of the first-order Bessel function.
 * \note
 * From the definition, it is undefined for non-positive \a x.
 */
__ZM_EXPORT double zBesselY1(double x);

/*! \brief the second kind of n-order Bessel function.
 * \a n is an integer index.
 * \note
 * From the definition, it is undefined for non-positive \a x.
 */
__ZM_EXPORT double zBesselY(int n, double x);

/*! \brief the first kind of the zero-order modified Bessel function. */
__ZM_EXPORT double zBesselI0(double x);

/*! \brief the first kind of the first-order modified Bessel function. */
__ZM_EXPORT double zBesselI1(double x);

/*! \brief the first kind of n-order modified Bessel function.
 * \a n is an integer index. */
__ZM_EXPORT double zBesselI(int n, double x);

/*! \brief the second kind of the zero-order modified Bessel function.
 * \note
 * From the definition, it is undefined for non-positive \a x.
 */
__ZM_EXPORT double zBesselK0(double x);

/*! \brief the second kind of the first-order modified Bessel function.
 * \note
 * From the definition, it is undefined for non-positive \a x.
 */
__ZM_EXPORT double zBesselK1(double x);

/*! \brief the second kind of n-order modified Bessel function.
 * \a n is an integer index.
 * \note
 * From the definition, it is undefined for non-positive \a x.
 */
__ZM_EXPORT double zBesselK(int n, double x);

/*! \} */

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace sf {
inline double besselJ0(double x){ return zBesselJ0( x ); }
inline double besselJ1(double x){ return zBesselJ1( x ); }
inline double besselJ(int n, double x){ return zBesselJ( n, x ); }
inline double besselY0(double x){ return zBesselY0( x ); }
inline double besselY1(double x){ return zBesselY1( x ); }
inline double besselY(int n, double x){ return zBesselY( n, x ); }
inline double besselI0(double x){ return zBesselI0( x ); }
inline double besselI1(double x){ return zBesselI1( x ); }
inline double besselI(int n, double x){ return zBesselI( n, x ); }
inline double besselK0(double x){ return zBesselK0( x ); }
inline double besselK1(double x){ return zBesselK1( x ); }
inline double besselK(int n, double x){ return zBesselK( n, x ); }
} } /* namespace zm::sf */
#endif /* __cplusplus */

#endif /* __ZM_SF_BESSEL_H__ */
