/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ip_spline - interpolation: spline interpolation.
 */

#ifndef __ZM_IP_SPLINE_H__
#define __ZM_IP_SPLINE_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief value on Ferguson curve.
 *
 * zFergusonVal() returns a value on a Ferguson curve, which connects two boundary values \a x0 and \a x1
 * with specified gradients \a v0 and \a v1, respectively, by a cubic Hermite functions. \a term is the
 * interval between the boundaries. \a t is the current time, which should be between 0 and \a term.
 * In C++, it is also available as zm::ip::ferguson().
 * \return
 * zFergusonVal() returns the computed value on a Ferguson curve corresponding to \a t/\a term.
 */
__ZM_EXPORT double zFergusonVal(double t, double term, double x0, double v0, double x1, double v1);

/* \brief create spline interpolator.
 *
 * zIPCreateSpline() creates a 3rd-order spline interpolator \a ip, which expresses each segment between
 * two successive points by a cubic polynomial with keeping the continuity of velocity and acceleration
 * at every point. \a seq is a sequence of points to be interpolated, which has to include at least two
 * points.
 * \a v1 and \a v2 are the velocities at the beginning point and the termination point, respectively.
 * If \a v1 (or \a v2) is the null pointer, the beginning (or termination) point is a free edge, where
 * the acceleration is zero. Otherwise, it is a fixed edge, where the velocity is \a v1 (or \a v2).
 * \return
 * zIPCreateSpline() returns the true value when it succeeds to create the interpolator. Otherwise, it
 * returns the false value. The false value is also returned if the size of \a v1 or \a v2 does not
 * match that of the points.
 */
__ZM_EXPORT bool zIPCreateSpline(zIP *ip, const zSeq *seq, const zVec v1, const zVec v2);

/*! \brief find coefficients of a cubic polynomial of a segment of a spline interpolation.
 *
 * zIPSplineCoeff() finds coefficients of a cubic polynomial of the \a i th segment of a spline interpolator
 * \a ip. Namely, \a a, \a b, \a c, and \a d corresponds to the following expression:
 * x = \a a (t-t_\a i)^3 + \a b (t-t_\a i)^2 + \a c (t-t_\a i) + \a d
 * \return
 * zIPSplineCoeff() returns the false value if the sizes of \a a, \a b, \a c, \a d, and internal vectors
 * of \a ip are not equal. Otherwise, it returns the true value.
 */
__ZM_EXPORT bool zIPSplineCoeff(const zIP *ip, int i, zVec a, zVec b, zVec c, zVec d);

/*! \brief create a Piecewise Cubic Hermite Interporating Polynomial interpolator.
 *
 * zIPCreatePCHIP() creates a Piecewise Cubic Hermite Interporating Polynomial interpolator \a ip.
 * \a seq is a sequence of points to be interpolated.
 * It connects a series of monotonously increasing/decreasing points by monotonously increasing/decreasing
 * continuous curve.
 * The algorithm to create the interpolator was proposed by F. N. Fritsch and R. E. Carlson in 1980.
 * \a seq has to include at least three points.
 * \return
 * zIPCreatePCHIP() returns the true value when it succeeds to create the interpolator. Otherwise, it
 * returns the false value.
 */
__ZM_EXPORT bool zIPCreatePCHIP(zIP *ip, const zSeq *seq);

/* methods of spline interpolator with free edges at both endpoints and PCHIP interpolator */
__ZM_EXPORT const zIPCom zm_ip_com_spline; /* "spline" */
__ZM_EXPORT const zIPCom zm_ip_com_pchip;  /* "pchip" */

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace ip {
inline double ferguson(double t, double term, double x0, double v0, double x1, double v1){ return zFergusonVal( t, term, x0, v0, x1, v1 ); }
inline bool createSpline(zIP &ip, const zSeq &seq, const zVec v1, const zVec v2){ return zIPCreateSpline( &ip, &seq, v1, v2 ); }
inline bool createPCHIP(zIP &ip, const zSeq &seq){ return zIPCreatePCHIP( &ip, &seq ); }
} } /* namespace zm::ip */
#endif /* __cplusplus */

#endif /* __ZM_IP_SPLINE_H__ */
