/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ip_akima - interpolation: Akima's interpolation (1970).
 */

#ifndef __ZM_IP_AKIMA_H__
#define __ZM_IP_AKIMA_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief create Akima interpolator.
 *
 * zIPCreateAkima() creates an Akima interpolator \a ip proposed by H. Akima in 1970:
 *   H. Akima, A New Method of Interpolation and Smooth Curve Fitting Based on Local Procedures,
 *   Journal of the Association for Computing Machinery, 17(4):589-602, 1970.
 * \a seq is a sequence of points to be interpolated.
 * It connects the points in a similar way to a handwriting.
 *
 * zIPCreateModifiedAkima() creates a modified Akima interporator \a ip from a sequence of points \a seq
 * to be interpolated.
 * \a seq has to include at least three points.
 * \return
 * zIPCreateAkima() and zIPCreateModifiedAkima() return the true value when they succeed to create the
 * interpolator. Otherwise, the false value is returned.
 */
__ZM_EXPORT bool zIPCreateAkima(zIP *ip, const zSeq *seq);
__ZM_EXPORT bool zIPCreateModifiedAkima(zIP *ip, const zSeq *seq);

/* methods of Akima and modified Akima interpolators */
__ZM_EXPORT const zIPCom zm_ip_com_akima;          /* "akima" */
__ZM_EXPORT const zIPCom zm_ip_com_modified_akima; /* "modified_akima" */

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace ip {
inline bool createAkima(zIP &ip, const zSeq &seq){ return zIPCreateAkima( &ip, &seq ); }
inline bool createModifiedAkima(zIP &ip, const zSeq &seq){ return zIPCreateModifiedAkima( &ip, &seq ); }
} } /* namespace zm::ip */
#endif /* __cplusplus */

#endif /* __ZM_IP_AKIMA_H__ */
