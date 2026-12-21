/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ip_chebyshev - interpolation: Chebyshev's interpolation.
 */

#ifndef __ZM_IP_CHEBYSHEV_H__
#define __ZM_IP_CHEBYSHEV_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* Chebyshev's interpolation interpolates n points by a combination of Chebyshev base functions.
 * The sequence has to include at least two points. */
__ZM_EXPORT bool zIPCreateChebyshev(zIP *ip, const zSeq *seq);

/* methods of Chebyshev interpolator */
__ZM_EXPORT const zIPCom zm_ip_com_chebyshev; /* "chebyshev" */

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace ip {
inline bool createChebyshev(zIP &ip, const zSeq &seq){ return zIPCreateChebyshev( &ip, &seq ); }
} } /* namespace zm::ip */
#endif /* __cplusplus */

#endif /* __ZM_IP_CHEBYSHEV_H__ */
