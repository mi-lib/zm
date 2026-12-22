/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ip_pex - interpolation: polynomial function.
 */

#ifndef __ZM_IP_PEX_H__
#define __ZM_IP_PEX_H__

/* NOTE: never include this header file in user programs. */

#include <zm/zm_pex.h>

/*! \struct zPexIP
 * \brief polynomial function class.
 *
 * zPexIP is a class for the polynomial function, which is mathematically expressed as
 *   f(x) = c0 + c1*t/T + c2*(t/T)^2 + c3*(t/T)^3 + ...,
 * where \a x is the output variable and \a t is the input variable. It assumes that
 * \a x is for displacement and \a t is for time. \a T represents the total duration
 * during which \a t is defined.
 * zPexIP stores the coefficients \a c0, \a c1, ..., up to the dimension of the function.
 *
 * In C++, zPexIP() initializes an empty function, and zPexIP(term, dim) allocates a function, which
 * throws std::invalid_argument if \a term is zero or \a dim is negative, and std::bad_alloc if it fails
 * to allocate memory. The destructor frees the function. The copy constructor is not available, while
 * the move constructor is. The methods alloc(), createBoundary(), createLSM() and createBoundaryLSM()
 * free the function in advance, while init() does not in the same way with zPexIPInit().
 * \sa
 * zPex
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zPexIP ){
  double term;
  zPex c;
#ifdef __cplusplus
  zPexIP() : term{1}, c{NULL} {}
  zPexIP(double _term, int _dim);
  zPexIP(const zPexIP &) = delete;
  zPexIP(zPexIP &&src) noexcept : term{src.term}, c{src.c} { src.term = 1; src.c = NULL; }
  zPexIP &operator=(const zPexIP &) = delete;
  ~zPexIP();
  void init();
  bool alloc(double _term, int _dim);
  void _free();
  int dim() const;
  void setTerm(double _term);
  double coeff(int i) const;
  void setCoeff(int i, double val);
  bool createBoundary(double _term, double x1, double v1, double a1, double x2, double v2, double a2, const zVec v=NULL);
  bool createLSM(double _term, int _dim, const zVec t, const zVec x);
  bool createBoundaryLSM(double _term, double x1, double v1, double a1, double x2, double v2, double a2, int _dim, const zVec t, const zVec x);
  double val(double t) const;
  double vel(double t) const;
  double acc(double t) const;
  void fprint(FILE *fp=stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zPexIPDim(p)          zPexDim( (p)->c )

#define zPexIPTerm(p)         (p)->term
#define zPexIPSetTerm(p,t)    ( (p)->term = (t) )

#define zPexIPCoeff(p,i)      zPexCoeff((p)->c,i)
#define zPexIPSetCoeff(p,i,v) zPexSetCoeff((p)->c,i,v)

/*! \brief initialize, allocate and free a polynomial function.
 *
 * zPexIPInit() initializes a polynomial function \a pc as an empty function, which can be freed
 * by zPexIPFree().
 *
 * zPexIPAlloc() allocates a new polynomial function \a pc with a dimension \a dim.
 * \a term is the total duration during which the function is defined.
 *
 * zPexIPFree() frees inner parameters of the polynomial function \a pc, and initializes it.
 * \return
 * zPexIPAlloc() returns the true value if it succeeds to allocate internal variables.
 * Otherwise, it returns the false value.
 *
 * zPexIPInit() and zPexIPFree() do not return any value.
 */
__ZM_EXPORT void zPexIPInit(zPexIP *pc);
__ZM_EXPORT bool zPexIPAlloc(zPexIP *pc, double term, int dim);
__ZM_EXPORT void zPexIPFree(zPexIP *pc);

/*! \brief creates a polynomial function from the boundary conditions and a sequence of points to fit.
 *
 * zPexIPCreateBoundary() creates a polynomial function \a pc that satisfies the specified
 * boundary conditions. The conditions are defined by the total duration \a term, the initial
 * displacement \a x1, velocity \a v1, and acceleration \a a1, and the terminal displacement
 * \a x2, velocity \a v2, and acceleration \a a2. Namely,
 *                f(0) = \a x1
 *            df(0)/dt = \a v1
 *        d^2f(0)/dt^2 = \a a1
 *          f(\a term) = \a x2
 *      df(\a term)/dt = \a v2
 *  d^2f(\a term)/dt^2 = \a a2
 * \a v is for the coefficients of the third-order to n-3 order terms, where n is the
 * dimension of \a pc, which is the size of \a v +5. The null pointer is acceptable as \a v,
 * in which case the dimension will be 5. The remaining coefficients are calculated from
 * the specified boundary condition.
 *
 * zPexIPCreateLSM() creates a polynomial function \a pc so that the error from the sequence of
 * points {(t_i, x_i)} specified by vectors \a t and \a x is minimized based on the least square
 * method. \a term is the total duration of the function, and \a dim is the dimension of the
 * polynomial. The points have to include at least \a dim+1 different values of t_i so that the
 * polynomial function is uniquely determined.
 *
 * zPexIPCreateBoundaryLSM() creates a polynomial function \a pc that satisfies the boundary
 * conditions specified by \a term, \a x1, \a v1, \a a1, \a x2, \a v2, and \a a2, and
 * minimizes the error from the sequence of points {(t_i, x_i)} specified by vectors \a t and
 * \a x under the conditions. The meanings of those arguments are the same with those for
 * zPexIPCreateBoundary() and zPexIPCreateLSM(). \a dim is the dimension of the polynomial, which
 * has to be at least 5. The points have to include at least \a dim-5 different values of t_i
 * other than 0 and \a term so that the polynomial function is uniquely determined.
 * \return
 * zPexIPCreateBoundary(), zPexIPCreateLSM() and zPexIPCreateBoundaryLSM() return the true value
 * if they succeed to create the polynomial function, or the false value otherwise.
 * zPexIPCreateLSM() and zPexIPCreateBoundaryLSM() output an error message and return the false
 * value if the polynomial function is not uniquely determined.
 * None of them free \a pc in advance. If they fail, \a pc is not allocated, so that it must not
 * be freed by zPexIPFree() unless it is initialized by zPexIPInit() in advance.
 */
__ZM_EXPORT bool zPexIPCreateBoundary(zPexIP *pc, double term, double x1, double v1, double a1, double x2, double v2, double a2, const zVec v);
__ZM_EXPORT bool zPexIPCreateLSM(zPexIP *pc, double term, int dim, const zVec t, const zVec x);
/*! \brief create a polynomial function from the boundary condition and a sequence of points to fit. */
__ZM_EXPORT bool zPexIPCreateBoundaryLSM(zPexIP *pc, double term, double x1, double v1, double a1, double x2, double v2, double a2, int dim, const zVec t, const zVec x);

/*! \brief value of polynomial function.
 *
 * \return
 * zPexIPVal() returns the value of a polynomial function \a pc at the time \a t.
 */
__ZM_EXPORT double zPexIPVal(const zPexIP *pc, double t);

/*! \brief velocity of a polynomial function. */
__ZM_EXPORT double zPexIPVel(const zPexIP *pc, double t);

/*! \brief acceleration of a polynomial function. */
__ZM_EXPORT double zPexIPAcc(const zPexIP *pc, double t);

/*! \brief print a polynomial function.
 *
 * zPexIPFPrint() prints out a polynomial function \a pc in the expression form with polynomial terms.
 *
 * zPexIPPrint() prints \a pc to the standerd output.
 * \return
 * zPexIPFPrint() and zPexIPPrint() return no value.
 */
__ZM_EXPORT void zPexIPFPrint(FILE *fp, const zPexIP *pc);
#define zPexIPPrint(p) zPexIPFPrint( stdout, (p) )

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zPexIP::zPexIP(double _term, int _dim) : zPexIP(){
  if( _term == 0 ) throw std::invalid_argument( "zPexIP: zero term" );
  if( _dim < 0 ) throw std::invalid_argument( "zPexIP: negative dimension" );
  if( !zPexIPAlloc( this, _term, _dim ) ) throw std::bad_alloc();
}
inline zPexIP::~zPexIP(){ zPexIPFree( this ); }
inline void zPexIP::init(){ zPexIPInit( this ); }
inline bool zPexIP::alloc(double _term, int _dim){
  zPexIPFree( this );
  return zPexIPAlloc( this, _term, _dim );
}
inline void zPexIP::_free(){ zPexIPFree( this ); }
inline int zPexIP::dim() const { return zPexIPDim( this ); }
inline void zPexIP::setTerm(double _term){ zPexIPSetTerm( this, _term ); }
inline double zPexIP::coeff(int i) const { return zPexIPCoeff( this, i ); }
inline void zPexIP::setCoeff(int i, double val){ zPexIPSetCoeff( this, i, val ); }
inline bool zPexIP::createBoundary(double _term, double x1, double v1, double a1, double x2, double v2, double a2, const zVec v){
  zPexIPFree( this );
  return zPexIPCreateBoundary( this, _term, x1, v1, a1, x2, v2, a2, v );
}
inline bool zPexIP::createLSM(double _term, int _dim, const zVec t, const zVec x){
  zPexIPFree( this );
  return zPexIPCreateLSM( this, _term, _dim, t, x );
}
inline bool zPexIP::createBoundaryLSM(double _term, double x1, double v1, double a1, double x2, double v2, double a2, int _dim, const zVec t, const zVec x){
  zPexIPFree( this );
  return zPexIPCreateBoundaryLSM( this, _term, x1, v1, a1, x2, v2, a2, _dim, t, x );
}
inline double zPexIP::val(double t) const { return zPexIPVal( this, t ); }
inline double zPexIP::vel(double t) const { return zPexIPVel( this, t ); }
inline double zPexIP::acc(double t) const { return zPexIPAcc( this, t ); }
inline void zPexIP::fprint(FILE *fp) const { zPexIPFPrint( fp, this ); }
#endif /* __cplusplus */

#endif /* __ZM_IP_PEX_H__ */
