/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_data.h
 * \brief data analysis.
 * \author Zhidao
 */

#ifndef __ZM_DATA_H__
#define __ZM_DATA_H__

#include <zm/zm_misc.h>

__BEGIN_DECLS

/* basic statistics computation */

/*! \brief the maximum value in data.
 *
 * zDataMax() finds the maximum element of data \a data.
 * \a size is the size of \a data.
 * The index of the maximum element is stored where \a im points, unless it is the null pointer.
 * \retval the maximum value of \a data.
 */
__ZM_EXPORT double zDataMax(const double *data, int size, int *im);

/*! \brief the minimum value in data.
 *
 * zDataMin() finds the minimum element of data \a data.
 * \a size is the size of \a data.
 * The index of the minimum element is stored where \a im points, unless it is the null pointer.
 */
__ZM_EXPORT double zDataMin(const double *data, int size, int *im);

/*! \brief minimum and maximum elements of data.
 *
 * zDataMinMax() finds the minimum and maximum elements of data \a data.
 * \a size is the size of the array \a data.
 * The minimum and maximum values are stored where \a min and \a max point, respectively, unless
 * they are the null pointers.
 * The indices of the minimum and maximum elements are stored where \a imin and \a imax point,
 * respectively, unless they are the null pointers.
 * \return
 * zDataMinMax() does not return any values.
 */
__ZM_EXPORT void zDataMinMax(const double *data, int size, double *min, int *imin, double *max, int *imax);

/*! \brief the maximum absolute value in data.
 *
 * zDataAbsMax() finds the maximum absolute element of data \a data.
 * \a size is the size of \a data.
 * The index of the maximum element is stored where \a im points, unless it is the null pointer.
 */
__ZM_EXPORT double zDataAbsMax(const double *data, int size, int *im);

/*! \brief the minimum absolute value in data.
 *
 * zDataAbsMax() finds the minimum absolute element of data \a data.
 * \a size is the size of \a data.
 * The index of the minimum element is stored where \a im points, unless it is the null pointer.
 */
__ZM_EXPORT double zDataAbsMin(const double *data, int size, int *im);

/*! \brief the summation of data.
 *
 * \a size is the size of data.
 */
__ZM_EXPORT double zDataSum(const double *data, int size);

/*! \brief the mean of data.
 *
 * \a size is the size of data.
 */
__ZM_EXPORT double zDataMean(const double *data, int size);

/*! \brief the variance of data.
 *
 * \a size is the size of data.
 */
__ZM_EXPORT double zDataVar(const double *data, int size);

/*! \brief the standard deviation of data.
 *
 * \a size is the size of data.
 */
__ZM_EXPORT double zDataStandardDeviation(const double *data, int size);

/*! \brief check if a value is included in data.
 *
 * zDataIsIncluded() checks if a value \a val is included in
 * a data set \a data. \a size is the size of the data.
 * \a tol is the tolerance to regard two values as the same.
 * \sa zIsEqual
 */
__ZM_EXPORT bool zDataIsIncluded(const double *data, int size, double val, double tol);

/*! \brief pick up peaks a data sequence. */
__ZM_EXPORT zIndex zDataPeak(double src[], int size, int w);

/*! \brief sort an array of double-precision floating-point vector in the descent order. */
__ZM_EXPORT double *zDataSort(double data[], int size);

/*! \brief sort an integer vector in the descent order of the corresponding samples. */
__ZM_EXPORT zIndex zDataSortIndex(double data[], int size, zIndex index);

/*! \brief sort an integer vector in the descent order of absolute values of the corresponding samples. */
__ZM_EXPORT zIndex zDataSortAbsIndex(double data[], int size, zIndex index);

/*! \brief select data of an array of double-precision floating-point values at the designated position in the ascent order. */
__ZM_EXPORT double zDataSelect(double data[], int size, int select_order);

/* median of an array of double-precision floating-point values. */
__ZM_EXPORT double zDataMedian(double data[], int size);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace data {
inline double max(const double *data, int size, int *im){ return zDataMax( data, size, im ); }
inline double min(const double *data, int size, int *im){ return zDataMin( data, size, im ); }
inline void minMax(const double *data, int size, double *min, int *imin, double *max, int *imax){ zDataMinMax( data, size, min, imin, max, imax ); }
inline double absMax(const double *data, int size, int *im){ return zDataAbsMax( data, size, im ); }
inline double absMin(const double *data, int size, int *im){ return zDataAbsMin( data, size, im ); }
inline double sum(const double *data, int size){ return zDataSum( data, size ); }
inline double mean(const double *data, int size){ return zDataMean( data, size ); }
inline double var(const double *data, int size){ return zDataVar( data, size ); }
inline double standardDeviation(const double *data, int size){ return zDataStandardDeviation( data, size ); }
inline bool isIncluded(const double *data, int size, double val, double tol){ return zDataIsIncluded( data, size, val, tol ); }
inline zIndex peak(double src[], int size, int w){ return zDataPeak( src, size, w ); }
inline double *sort(double data[], int size){ return zDataSort( data, size ); }
inline zIndex sortIndex(double data[], int size, zIndex index){ return zDataSortIndex( data, size, index ); }
inline zIndex sortAbsIndex(double data[], int size, zIndex index){ return zDataSortAbsIndex( data, size, index ); }
inline double select(double data[], int size, int select_order){ return zDataSelect( data, size, select_order ); }
inline double median(double data[], int size){ return zDataMedian( data, size ); }
} } /* namespace zm::data */
#endif /* __cplusplus */

#endif /* __ZM_DATA_H__ */
