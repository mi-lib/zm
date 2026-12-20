/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_fourier - Fourier series.
 */

#ifndef __ZM_FOURIER_H__
#define __ZM_FOURIER_H__

#include <zm/zm_misc.h>

/*! \struct zFourier
 * \brief finite Fourier series class
 *
 * In C++, zFourier(n) allocates a Fourier series of \a n terms with all coefficients zero (see
 * zFourierAlloc()), and the destructor frees it. It throws std::invalid_argument if \a n is not
 * positive, and std::bad_alloc if it fails to allocate memory. A Fourier series cannot be copied,
 * while it can be moved. The methods return the same with the corresponding functions, where alloc()
 * frees the previous coefficients in advance.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zFourier ){
  int n;      /*!< \brief number of terms */
  double *sc; /*!< \brief coefficients on sine terms */
  double *cc; /*!< \brief coefficients on cosine terms */
#ifdef __cplusplus
  zFourier() : n{0}, sc{NULL}, cc{NULL} {}
  explicit zFourier(int _n);
  zFourier(const zFourier &) = delete;
  zFourier(zFourier &&src) noexcept : n{src.n}, sc{src.sc}, cc{src.cc} { src.n = 0; src.sc = src.cc = NULL; }
  zFourier &operator=(const zFourier &) = delete;
  ~zFourier();
  zFourier *alloc(int _n);
  void _free();
  bool setSinCoeff(int i, double c);
  bool setCosCoeff(int i, double c);
  double val(double t) const;
  double vel(double t) const;
  double acc(double t) const;
  void fprint(FILE *fp=stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief set a coefficient on a sine term without checking the index. */
#define zFourierSetSinCoeffNC(f,i,c) ( (f)->sc[i] = (c) )
/*! \brief set a coefficient on a cosine term without checking the index. */
#define zFourierSetCosCoeffNC(f,i,c) ( (f)->cc[i] = (c) )

/*! \brief set a coefficient on a sine term. */
#define zFourierSetSinCoeff(f,i,c) ( (i) >= 0 && (i) < (f)->n ? zFourierSetSinCoeffNC( f, i, (i) == 0 ? 0 : (c) ) : 0)
/*! \brief set a coefficient on a cosine term. */
#define zFourierSetCosCoeff(f,i,c) ( (i) >= 0 && (i) < (f)->n ? zFourierSetCosCoeffNC( f, i, c ) : 0 )

/*! \brief allocate internal memory for Fourier series. */
__ZM_EXPORT zFourier *zFourierAlloc(zFourier *f, int n);

/*! \brief free internal memory for Fourier series. */
__ZM_EXPORT void zFourierFree(zFourier *f);

/*! \brief value of a Fourier series. */
__ZM_EXPORT double zFourierVal(const zFourier *f, double t);

/*! \brief velocity of a Fourier series. */
__ZM_EXPORT double zFourierVel(const zFourier *f, double t);

/*! \brief acceleration of a Fourier series. */
__ZM_EXPORT double zFourierAcc(const zFourier *f, double t);

/*! \brief print out coefficients of a Fourier series. */
__ZM_EXPORT void zFourierFPrint(FILE *fp, const zFourier *fourier);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zFourier::zFourier(int _n) : zFourier(){
  if( _n < 1 ) throw std::invalid_argument( "zFourier: invalid number of terms" );
  if( !zFourierAlloc( this, _n ) ) throw std::bad_alloc();
}
inline zFourier::~zFourier(){ zFourierFree( this ); }
inline zFourier *zFourier::alloc(int _n){
  zFourierFree( this );
  return zFourierAlloc( this, _n );
}
inline void zFourier::_free(){ zFourierFree( this ); }
inline bool zFourier::setSinCoeff(int i, double c){ return i >= 0 && i < n ? ( zFourierSetSinCoeffNC( this, i, i == 0 ? 0 : c ), true ) : false; }
inline bool zFourier::setCosCoeff(int i, double c){ return i >= 0 && i < n ? ( zFourierSetCosCoeffNC( this, i, c ), true ) : false; }
inline double zFourier::val(double t) const { return zFourierVal( this, t ); }
inline double zFourier::vel(double t) const { return zFourierVel( this, t ); }
inline double zFourier::acc(double t) const { return zFourierAcc( this, t ); }
inline void zFourier::fprint(FILE *fp) const { zFourierFPrint( fp, this ); }
#endif /* __cplusplus */

#endif /* __ZM_FOURIER_H__ */
