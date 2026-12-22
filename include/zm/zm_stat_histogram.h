/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_stat_histogram.h
 * \brief statistics: histogram.
 * \author Zhidao
 */

#ifndef __ZM_STAT_HISTOGRAM_H__
#define __ZM_STAT_HISTOGRAM_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zHistogram
 * \brief histogram class.
 *
 * In C++, zHistogram(min, max, num) allocates \a num bins over [\a min, \a max) (see
 * zHistogramAllocBin()), zHistogram(data, size, min, max, num) and zHistogram(data, size, num) create a
 * histogram of data (see zHistogramCreate() and zHistogramCreateAuto()), and the destructor destroys
 * it. They throw std::invalid_argument if \a num is not positive (less than two for the automatic
 * range) or \a min is not less than \a max, and std::bad_alloc if they fail to allocate memory. A
 * histogram cannot be copied, while it can be moved. The methods return the same with the corresponding
 * functions, where allocBin(), create() and createAuto() destroy the previous bins in advance, while
 * init() does not in the same way with zHistogramInit().
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zHistogram ){
  double min; /*!< \brief minimum value */
  double max; /*!< \brief maximum value */
  zIndex bin; /*!< \brief bin */
#ifdef __cplusplus
  zHistogram() : min{0}, max{0}, bin{NULL} {}
  zHistogram(double _min, double _max, size_t num);
  zHistogram(const double data[], size_t size, double _min, double _max, size_t num);
  zHistogram(const double data[], size_t size, int num);
  zHistogram(const zHistogram &) = delete;
  zHistogram(zHistogram &&src) noexcept : min{src.min}, max{src.max}, bin{src.bin} { src.bin = NULL; }
  zHistogram &operator=(const zHistogram &) = delete;
  ~zHistogram();
  zHistogram *init();
  zHistogram *allocBin(double _min, double _max, size_t num);
  zHistogram *create(const double data[], size_t size, double _min, double _max, size_t num);
  zHistogram *createAuto(const double data[], size_t size, int num);
  void destroy();
  void vote(double val);
  int binSize() const;
  int binCount(int i) const;
  void binClear();
  double binMin(int i) const;
  double binMax(int i) const;
  double binMid(int i) const;
  void fprint(FILE *fp=stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zHistogramBinSize(histogram)    zIndexSize( (histogram)->bin )
#define zHistogramBinCount(histogram,i) zIndexElem( (histogram)->bin, i )
#define zHistogramBinClear(histogram)   zIndexZero( (histogram)->bin )

/*! \brief initialize a histogram to have no bins. */
__ZM_EXPORT zHistogram *zHistogramInit(zHistogram *histogram);
/*! \brief allocate bin of a histogram. */
__ZM_EXPORT zHistogram *zHistogramAllocBin(zHistogram *histogram, double min, double max, size_t num);
/*! \brief destroy a histogram, which is initialized to have no bins after it. */
__ZM_EXPORT void zHistogramDestroy(zHistogram *histogram);
/*! \brief vote a data and increment bin of a histogram. */
__ZM_EXPORT void zHistogramVote(zHistogram *histogram, double val);

/*! \brief create a histogram from data and specified range. */
__ZM_EXPORT zHistogram *zHistogramCreate(zHistogram *histogram, const double data[], size_t size, double min, double max, size_t num);
/*! \brief create a histogram from data by automatically adjust range. */
__ZM_EXPORT zHistogram *zHistogramCreateAuto(zHistogram *histogram, const double data[], size_t size, int num);

/* minimum value of the range of a bin. */
__ZM_EXPORT double zHistogramBinMin(const zHistogram *histogram, int i);
/* maximum value of the range of a bin. */
__ZM_EXPORT double zHistogramBinMax(const zHistogram *histogram, int i);
/* middle value of the range of a bin. */
__ZM_EXPORT double zHistogramBinMid(const zHistogram *histogram, int i);

/*! \brief print out a histogram to a file. */
__ZM_EXPORT void zHistogramFPrint(FILE *fp, const zHistogram *histogram);

__END_DECLS

#ifdef __cplusplus
inline void _zHistogramCheckArg(double min, double max, size_t num, const char *msg){
  if( num < 1 || !( min < max ) ) throw std::invalid_argument( msg );
}

/* C++ methods */
inline zHistogram::zHistogram(double _min, double _max, size_t num) : zHistogram(){
  _zHistogramCheckArg( _min, _max, num, "zHistogram: invalid range or number of bins" );
  if( !zHistogramAllocBin( this, _min, _max, num ) ) throw std::bad_alloc();
}
inline zHistogram::zHistogram(const double data[], size_t size, double _min, double _max, size_t num) : zHistogram(){
  _zHistogramCheckArg( _min, _max, num, "zHistogram: invalid range or number of bins" );
  if( !zHistogramCreate( this, data, size, _min, _max, num ) ) throw std::bad_alloc();
}
inline zHistogram::zHistogram(const double data[], size_t size, int num) : zHistogram(){
  if( num < 2 ) throw std::invalid_argument( "zHistogram: invalid number of bins" );
  if( !zHistogramCreateAuto( this, data, size, num ) ) throw std::bad_alloc();
}
inline zHistogram::~zHistogram(){ zHistogramDestroy( this ); }
inline zHistogram *zHistogram::init(){ return zHistogramInit( this ); }
inline zHistogram *zHistogram::allocBin(double _min, double _max, size_t num){
  zHistogramDestroy( this );
  return zHistogramAllocBin( this, _min, _max, num );
}
inline zHistogram *zHistogram::create(const double data[], size_t size, double _min, double _max, size_t num){
  zHistogramDestroy( this );
  return zHistogramCreate( this, data, size, _min, _max, num );
}
inline zHistogram *zHistogram::createAuto(const double data[], size_t size, int num){
  zHistogramDestroy( this );
  return zHistogramCreateAuto( this, data, size, num );
}
inline void zHistogram::destroy(){ zHistogramDestroy( this ); }
inline void zHistogram::vote(double val){ zHistogramVote( this, val ); }
inline int zHistogram::binSize() const { return zHistogramBinSize( this ); }
inline int zHistogram::binCount(int i) const { return zHistogramBinCount( this, i ); }
inline void zHistogram::binClear(){ zHistogramBinClear( this ); }
inline double zHistogram::binMin(int i) const { return zHistogramBinMin( this, i ); }
inline double zHistogram::binMax(int i) const { return zHistogramBinMax( this, i ); }
inline double zHistogram::binMid(int i) const { return zHistogramBinMid( this, i ); }
inline void zHistogram::fprint(FILE *fp) const { zHistogramFPrint( fp, this ); }
#endif /* __cplusplus */

#endif /* __ZM_STAT_HISTOGRAM_H__ */
