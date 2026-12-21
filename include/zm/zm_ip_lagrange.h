/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ip_lagrange - interpolation: Lagrange's interpolation.
 */

#ifndef __ZM_IP_LAGRANGE_H__
#define __ZM_IP_LAGRANGE_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* \brief create Lagrange interpolator.
 *
 * zIPCreateLagrange() creates a Lagrange interpolator \a ip.
 * It connects given n points by n-1 th order polynomial curve.
 * \a seq is a sequence of points to be interpolated.
 * \return
 * zIPCreateLagrange() returns the true value when it succeeds to create the interpolator. Otherwise, it
 * returns the false value.
 */
__ZM_EXPORT bool zIPCreateLagrange(zIP *ip, const zSeq *seq);

/* methods of Lagrange interpolator */
__ZM_EXPORT const zIPCom zm_ip_com_lagrange; /* "lagrange" */

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace ip {
inline bool createLagrange(zIP &ip, const zSeq &seq){ return zIPCreateLagrange( &ip, &seq ); }
} } /* namespace zm::ip */
#endif /* __cplusplus */

#endif /* __ZM_IP_LAGRANGE_H__ */
