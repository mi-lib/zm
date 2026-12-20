/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_savgol.h
 * \brief Savitzky-Golay's smoothing filter.
 * \author Zhidao
 */

#ifndef __ZM_SAVGOL_H__
#define __ZM_SAVGOL_H__

#include <zm/zm_ip.h>

__BEGIN_DECLS

/*! \brief smooth a data sequence based on Savitzky-Golay's method.
 *
 * zSavGol() smooths a data sequence \a src of \a size samples based on Savitzky-Golay's method,
 * and puts the result into \a dest. A polynomial of dimension \a dim is fitted to the samples in
 * a window of \a w samples centered at each sample, where the first and the last windows are used
 * at the both ends of the sequence.
 * zSavGolDiff() computes the derivative of the smoothed sequence in the same way, where the
 * interval between two successive samples is regarded as one.
 * \return
 * zSavGol() and zSavGolDiff() return the false value if \a w is less than one or
 * greater than \a size, the polynomial is not uniquely determined, or they fail to allocate
 * memory. Otherwise, the true value is returned.
 */
__ZM_EXPORT bool zSavGol(double src[], int size, int w, int dim, double dest[]);
__ZM_EXPORT bool zSavGolDiff(double src[], int size, int w, int dim, double dest[]);

/*! \brief pick up peaks of a smoothed data sequence based on Savitzky-Golay's method. */
__ZM_EXPORT zIndex zSavGolPeak(double src[], int size, int w, int dim);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace savgol {
inline bool smooth(double src[], int size, int w, int dim, double dest[]){ return zSavGol( src, size, w, dim, dest ); }
inline bool diff(double src[], int size, int w, int dim, double dest[]){ return zSavGolDiff( src, size, w, dim, dest ); }
inline zIndex peak(double src[], int size, int w, int dim){ return zSavGolPeak( src, size, w, dim ); }
} } /* namespace zm::savgol */
#endif /* __cplusplus */

#endif /* __ZM_SAVGOL_H__ */
