/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_intg.h
 * \brief numerical integrator.
 * \author Zhidao
 */

#ifndef __ZM_INTG_H__
#define __ZM_INTG_H__

#include <zm/zm_misc.h>

/* ********************************************************** */
/*! \defgroup intg numerical integrator.
 * \{ *//* ************************************************** */

/* ********************************************************** */
/*! \brief numerical integrator class.
 *
 * In C++, zIntg(s0, x0) initializes an integrator in the same way with zIntgInit(), where both
 * \a s0 and \a x0 are zero by default. The methods rect(), trapezoid() and quad() correspond to
 * zIntgRect(), zIntgTR() and zIntgQuad(), respectively.
 *//* ******************************************************* */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zIntg ){
  double s;  /*!< integral value */
  double x0; /*!< previous value */
  /*! \cond */
  double _dt, _x; /* for quadratic approximation */
  /*! \endcond */
#ifdef __cplusplus
  explicit zIntg(double _s0=0, double _x0=0);
  void init(double _s0, double _x0);
  double rect(double x, double dt);
  double trapezoid(double x, double dt);
  double quad(double x, double dt);
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief initialize numerical integrator.
 *
 * zIntgInit() initializes a numerical integrator \a intg.
 * \a s0 is the initial integral value, and \a x0 is the
 * initial function value to be integrated.
 */
__ZM_EXPORT void zIntgInit(zIntg *intg, double s0, double x0);

/*! \brief rectangular integration.
 *
 * zIntgRect() integrates sequential values based on
 * rectangular formula. \a x is the latest function value
 * and \a dt is the discrete time step.
 */
__ZM_EXPORT double zIntgRect(zIntg *intg, double x, double dt);

/*! \brief trapezoidal integration.
 *
 * zIntgTR() integrates sequential values based on
 * trapezoidal formula. \a x is the latest function value
 * and \a dt is the discrete time step.
 */
__ZM_EXPORT double zIntgTR(zIntg *intg, double x, double dt);

/*! \brief quadratic approximation integration.
 *
 * zIntgQuad() integrates sequential values based on
 * quadratic approximation of the function. \a x is the latest
 * function value and \a dt is the discrete time step.
 */
__ZM_EXPORT double zIntgQuad(zIntg *intg, double x, double dt);

/*! \} */

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zIntg::zIntg(double _s0, double _x0){ zIntgInit( this, _s0, _x0 ); }
inline void zIntg::init(double _s0, double _x0){ zIntgInit( this, _s0, _x0 ); }
inline double zIntg::rect(double x, double dt){ return zIntgRect( this, x, dt ); }
inline double zIntg::trapezoid(double x, double dt){ return zIntgTR( this, x, dt ); }
inline double zIntg::quad(double x, double dt){ return zIntgQuad( this, x, dt ); }
#endif /* __cplusplus */

#endif /* __ZM_INTG_H__ */
