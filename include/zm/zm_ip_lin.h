/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ip_lin - interpolation: linear interpolation.
 */

#ifndef __ZM_IP_LIN_H__
#define __ZM_IP_LIN_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* \brief linear interpolator.
 *
 * zIPCreateLinear() creates a linear interpolator \a ip.
 * It connects given n points by segmented lines.
 * \a seq is a sequence of points to be interpolated.
 * \return
 * zIPCreateLinear() returns the true value when it succeeds to create the interpolator. Otherwise, it
 * returns the false value.
 */
__ZM_EXPORT bool zIPCreateLinear(zIP *ip, const zSeq *seq);

/* methods of linear interpolator */
__ZM_EXPORT const zIPCom zm_ip_com_linear; /* "linear" */

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace ip {
inline bool createLinear(zIP &ip, const zSeq &seq){ return zIPCreateLinear( &ip, &seq ); }
} } /* namespace zm::ip */
#endif /* __cplusplus */

#endif /* __ZM_IP_LIN_H__ */
