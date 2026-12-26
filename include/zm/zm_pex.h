/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_pex - polynomial expression class.
 */

#ifndef __ZM_PEX_H__
#define __ZM_PEX_H__

#include <zm/zm_stat.h>
#include <zm/zm_cvec.h>
#include <zm/zm_le.h>

/*! \struct zPexStruct and zPex
 * \brief polynomial expression class.
 *
 * zPex is a pointer to a vector of the coefficients of a polynomial in ascending order, where the
 * size of the vector is the dimension of the polynomial plus one. zPexStruct is the same with
 * zVecStruct in C.
 *
 * In C++, zPexStruct is derived from zVecStruct, and the following operators are available for
 * zPexStruct (not for zPex, which is a pointer):
 *  - unary -, binary +, - and *, and * and / by a scalar value, which return a new polynomial (see
 *    zPexAdd(), zPexSub() and zPexMul()). Binary +, - and * and * by a scalar value regulate the
 *    result (see zPexRegulate()).
 *  - += and -=, which directly modify the left-hand side (see zPexAddDRC() and zPexSubDRC()). If
 *    the dimension of the left-hand side is less than that of the right-hand side, the left-hand
 *    side is reallocated. An empty left-hand side (e.g. zPexStruct p;) is regarded as zero. The
 *    result is regulated (see zPexRegulate()).
 *  - *= and /= by a scalar value, which directly modify the left-hand side.
 *  - == and !=, which check if two polynomials exactly match (see zPexMatch()).
 * They throw std::invalid_argument if an operand is empty, zm::zero_division if divided by zero,
 * and std::bad_alloc if they fail to allocate memory.
 * Since the dimension of a polynomial is determined by operations, an assignment p = a releases
 * the coefficients of p, and then p takes over those of a if a is a temporary result of an
 * operation, or p is allocated and a is copied to it otherwise.
 * The copy constructor is not available, while a temporary result can initialize a polynomial
 * (e.g. zPexStruct p = a * b;).
 * The methods work in the same way with the corresponding functions. In particular, clone(),
 * div(), diff() and intg() return newly allocated polynomials, which have to be freed by zPexFree().
 * setCoeffList() takes the coefficients of any arithmetic type in ascending order, and returns
 * the null pointer if the number of them is not the dimension plus one.
 *
 * In C++, the following functions in the namespace zm::pex also return newly allocated polynomials:
 *  - zm::pex::alloc(dim), which is equivalent to zPexAlloc(dim).
 *  - zm::pex::cloneArray(array, dim), which is equivalent to zPexCloneArray(array, dim).
 *  - zm::pex::createList(a0, a1, ..., an), which creates a polynomial a0 + a1 x + ... + an x^n
 *    from values of any arithmetic type (cf. zPexCreateList()).
 *  - zm::pex::fromZTK(ztk), zm::pex::fscan(fp) and zm::pex::scan(), which are equivalent to
 *    zPexFromZTK(ztk), zPexFScan(fp) and zPexScan(), respectively.
 *  - zm::pex::expand(factor), which is equivalent to zPexExpand(factor) for a real vector factor, and
 *    to zPexCExpand(factor) for a complex vector factor.
 */
#ifdef __cplusplus
struct zPexStruct;
typedef zPexStruct *zPex;
struct zPexStruct : public zVecStruct {
  zPexStruct() {}
  explicit zPexStruct(int _dim);
  zPexStruct(zPexStruct &&src) noexcept : zVecStruct( std::move( src ) ) {}
  ~zPexStruct() {}
  zPexStruct &operator=(const zPexStruct &src);
  zPexStruct &operator=(zPexStruct &&src) noexcept;
  zPexStruct &operator+=(const zPexStruct &p);
  zPexStruct &operator-=(const zPexStruct &p);
  zPexStruct &operator*=(double k);
  zPexStruct &operator/=(double k);
  int dim() const;
  zPex copy(zPex dest) const;
  zPex copyArray(int _dim, const double array[]);
  zPex clone() const;
  template<typename... Args> zPex setCoeffList(Args... args);
  zPex regulate();
  bool div(const zPex f, zPex *q, zPex *r) const;
  zPex modulo(double a, zPex p) const;
  zPex diff() const;
  zPex intg() const;
  double val(double arg) const;
  zComplex val(const zComplex &arg) const;
  double diffVal(int _dim, double arg) const;
  bool equal(const zPexStruct &p, double tol=zTOL) const;
  void fprint(FILE *fp=stdout) const;
  char *exprSPrint(char *str, int size, char c) const;
  int exprFPrint(FILE *fp, char c) const;
  int exprXFPrint(FILE *fp=stdout) const;
  zPex _takeOver(zPex p);
};
#else
typedef zVecStruct zPexStruct;
typedef zVec zPex;
#endif /* __cplusplus */

__BEGIN_DECLS

/* n-dim polynomial has n+1 coeficients including the constant term. */
#define zPexDim(p)               ( zVecSizeNC(p) - 1 )
#define zPexCoeff(p,i)           zVecElemNC(p,i)

#define zPexCoeffHigh(p,i)       zPexCoeff(p,zPexDim(p)-(i))
#define zPexCoeffLow(p,i)        zPexCoeff(p,i)

#define zPexSetDim(p,d)          zVecSetSize(p,(d)+1)
#define zPexSetCoeff(p,i,c)      zVecSetElem(p,i,c)

#define zPexSetCoeffHigh(p,i,c)  zPexSetCoeff(p,zPexDim(p)-(i),c)
#define zPexSetCoeffLow(p,i,c)   zPexSetCoeff(p,i,c)

/*! \brief check if two polynomials are equal.
 *
 * zPexEqual() checks if two polynomials \a p1 and \a p2 are equal with a tolerance \a tol.
 * zPexMatch() checks if \a p1 and \a p2 exactly match.
 * For both, the coefficients of the dimensions higher than that of a polynomial are regarded as
 * zero. Hence, polynomials of different dimensions can be equal if the coefficients of the higher
 * dimensions are zero (see zPexRegulate()).
 */
__ZM_EXPORT bool zPexEqual(const zPex p1, const zPex p2, double tol);
__ZM_EXPORT bool zPexMatch(const zPex p1, const zPex p2);

#define zPexTouchup(p)           ( (zPex)zVecTouchup( p ) )

#define zPexAlloc(n)             ( (zPex)zVecAlloc( (n)+1 ) )
#define zPexFree(p)              zVecFree( p )
#define zPexCopy(s,d)            ( (zPex)zVecCopy( s, d ) )
#define zPexCopyArray(a,n,p)     ( (zPex)zVecCopyArray( a, (n)+1, p ) )
#define zPexClone(p)             ( (zPex)zVecClone( p ) )
#define zPexCloneArray(a,n)      ( (zPex)zVecCloneArray( a, (n)+1 ) )

#define zPexSetCoeffList(p, ...) ( (zPex)zVecSetElemList( p, __VA_ARGS__ ) )
#define zPexCreateList(s, ...)   ( (zPex)zVecCreateList( (s)+1, __VA_ARGS__ ) )

/*! \brief regulate a polynomial.
 *
 * zPexRegulate() regulates a polynomial \a p. The dimension of \a p is reduced so that the
 * coefficient of the highest dimension is non-zero. If all coefficients of \a p are zero, \a p
 * is reduced to the polynomial of dimension zero, the coefficient of which is zero.
 * \return
 * zPexRegulate() returns a pointer \a p.
 */
__ZM_EXPORT zPex zPexRegulate(zPex p);

/*! \brief direct addision and substraction of polynomial expression.
 *
 * zPexAddDRC() adds the polynomial expression \a p2 directly
 * to \a p1.
 *
 * zPexSubDRC() substracts the polynomial expression \a p2
 * directly from \a p1.
 * \return
 * Both zPexAddDRC() and zPexSubDRC() return a pointer \a p1.
 * \notes
 * The dimension of \a p1 must not be less than that of \a p2.
 */
__ZM_EXPORT zPex zPexAddDRC(zPex p1, const zPex p2);
__ZM_EXPORT zPex zPexSubDRC(zPex p1, const zPex p2);

/*! \brief arithmatic of polynomial expression.
 *
 * zPexAdd() adds two polynomial expressions \a p1 and \a p2,
 * and returns a pointer to the result, which is newly
 * allocated.
 *
 * zPexSub() substracts a polynomial expression \a p2 from
 * \a  p1, and returns a pointer to the result, which is
 * newly allocated.
 *
 * zPexMul() multiplies a polynomial expression \a p1 by
 * \a p2, and returns a pointer to the result, which is
 * newly allocated.
 *
 * zPexDiv() divides a polynomial expression \a p by \a f.
 * The quotient and the remainder are newly allocated, and
 * set where are pointed by \a q and \a r, respectively.
 * The results are regulated (see zPexRegulate()).
 * \return
 * zPexAdd(), zPexSub() and zPexMul() return a pointer to
 * the result.
 *
 * zPexDiv() returns the false value if \a f is the zero
 * polynomial or it fails to allocate memory, where \a q
 * and \a r are set for the null pointer. Otherwise, the
 * true value is returned.
 */
__ZM_EXPORT zPex zPexAdd(const zPex p1, const zPex p2);
__ZM_EXPORT zPex zPexSub(const zPex p1, const zPex p2);
__ZM_EXPORT zPex zPexMul(const zPex p1, const zPex p2);
__ZM_EXPORT bool zPexDiv(const zPex p, const zPex f, zPex *q, zPex *r);

/*! \brief expand factors into a polynomial expression.
 *
 * zPexExpand() and zPexCExpand() expand a factorial style into a polynomial
 * expression. Suppose \a factor is [a1 a2 ... aN], the corresponding
 * factorial style is (x-a1)(x-a2)...(x-aN).
 *
 * zPexExpand() accepts real-number factors given by a real vector, while
 * zPexCExpand() does complex-number factors by a complex vector.
 *
 * The result is newly allocated for both functions.
 * \note
 * The factors given to zPexCExpand() have to include only real numbers
 * and paired co-conjugate imaginary numbers.
 * \return
 * zPexExpand() and zPexCExpand() return a pointer to the result.
 */
__ZM_EXPORT zPex zPexExpand(const zVec factor);
__ZM_EXPORT zPex zPexCExpand(const zCVec factor);

/*! \brief compute modulo of a primary expression.
 *
 * zPexModulo() rearranges a given polynomial expression
 * \a p1 modulo a primary expression x+\a a.
 * Namely:
 *     \a p1: c_0 + c_1 x^1 + ... + c_n x^n
 *  -> \a p2: b_0 + b_1(x+\a a)^1 + ... + b_n (x+\a a)^n,
 * where \a p1 and \a p2 are equivalent.
 *
 * The resultant series of coefficients are stored in
 * \a p2. Note that \a p2 is that modulo x+\a a, so that
 * it should not be manipulated by ordinary PEX methods.
 * \notes
 * \a p1 and \a p2 must be in the same dimension.
 * \return
 * zPexModulo() returns a pointer \a p2 if \a p2 has the
 * same dimension with \a p1. Otherwise, the null pointer
 * is returned.
 */
__ZM_EXPORT zPex zPexModulo(const zPex p1, double a, zPex p2);

/*! \brief differentiate and integrate a polynomial expression.
 *
 * zPexDiff() differentiates a polynoimal expression \a p,
 * and returns a pointer to the result, which is newly
 * allocated. The derivative of a polynomial of dimension
 * zero is the zero polynomial of dimension zero.
 *
 * zPexIntg() integrates a polynoimal expression \a p.
 * The integration constant will be zero temporary. It
 * returns a pointer to the result, which is newly allocated.
 * \return
 * These functions return a pointer to the result.
 */
__ZM_EXPORT zPex zPexDiff(const zPex p);
__ZM_EXPORT zPex zPexIntg(const zPex p);

/*! \brief evaluate a polynomial expression for one argument.
 *
 * zPexVal() calculates the value of a polynomial
 * expression \a p, given an argument \a arg.
 *
 * zPexCVal() calculates the value of a polynomial
 * expression \a p, given a complex number argument
 * \a arg. The result is stored in \a c.
 *
 * zPexDiffVal() calculates the \a dim th differential
 * value of a polynomial expression \a p, given the
 * argument \a arg.
 * If \a dim is 0, zPexDivVal( \a p, 0, \a x ) returns
 * the same value with zPexVal( \a p, \a x ).
 * \return
 * zPexVal() and zPexDiffVal() returns the value
 * calculated.
 * zPexCVal() returns a pointer \a c.
 */
__ZM_EXPORT double zPexVal(const zPex p, double arg);
__ZM_EXPORT zComplex *zPexCVal(const zPex p, const zComplex *arg, zComplex *c);
__ZM_EXPORT double zPexDiffVal(const zPex p, int dim, double arg);

/*! \brief scan a polynomial expression from a ZTK processor. */
__ZM_EXPORT zPex zPexFromZTK(ZTK *ztk);

/*! \brief scan and print a polynomial expression.
 *
 * zPexFScan() scans the dimension and the coefficients of a
 * polynomial expression in ascending order from the current
 * position of a file \a fp, and creates a new polynomial.
 * zPexScan() scans them from the standerd input.
 *
 * zPexFPrint() prints the dimension and the coefficients of a
 * polynomial expression \a p in ascending order to the current
 * position of a file \a fp.
 * zPexPrint() prints them to the standerd output.
 * \return
 * zPexFScan() and zPexScan() return a pointer to the newly
 * allocated polynomial. If the dimension is not found or they
 * fail to allocate memory, the null pointer is returned.
 * zPexFPrint() and zPexPrint() return no values.
 */
__ZM_EXPORT zPex zPexFScan(FILE *fp);
#define zPexScan()      zPexFScan( stdin )
__ZM_EXPORT void zPexFPrint(FILE *fp, const zPex p);
#define zPexPrint(p)    zPexFPrint( stdout, p )

/*! \brief expression of a polynomial expression.
 *
 * zPexExprSPrint() prints a polynomial expression \a p in decending
 * absolute value order in the expression form to an array of
 * charactors \a str. \a size is the maximum number of charactors
 * \a str can store.
 * \a c is a letter that represents the base variable.
 *
 * zPexExprFPrint() prints a polynomial expression \a p in the same
 * format with zPexExprSPrint() to the current position of a file a fp.
 * zPexExprPrint() prints \a p to the standerd output.
 * zPexExprXFPrint() and zPexExprXPrint() are the same with zPexExprFPrint() and
 * zPexExprPrint(), respectively, with x as the base variable.
 * \return
 * zPexExprSPrint() returns a pointer \a str.
 * zPexExprFPrint() and zPexExprPrint() return the number of output charactors.
 */
__ZM_EXPORT char *zPexExprSPrint(char *str, int size, const zPex p, char c);
__ZM_EXPORT int zPexExprFPrint(FILE *fp, const zPex p, char c);
#define zPexExprPrint(p,c)   zPexExprFPrint( stdout, (p), (c) )
#define zPexExprXFPrint(f,p) zPexExprFPrint( (f), (p), 'x' )
#define zPexExprXPrint(p)    zPexExprPrint( p, 'x' )

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zPexStruct::zPexStruct(int _dim) : zVecStruct( _dim + 1 ){
  if( _dim < 0 ) throw std::invalid_argument( "zPexStruct: negative dimension" );
}
inline zPex zPexStruct::_takeOver(zPex p){
  if( !p ) return NULL;
  p->moveto( this );
  zPexFree( p );
  return this;
}
inline zPexStruct _zPexStructTakeOver(zPex p){
  zPexStruct ret;
  if( !ret._takeOver( p ) ) throw std::bad_alloc();
  return ret;
}
inline void _zPexStructCheck(const zPexStruct &p, const char *op){
  if( zVecSizeNC( &p ) <= 0 )
    throw std::invalid_argument( std::string( "zPexStruct::" ) + op + ": empty polynomial" );
}
inline zPexStruct &zPexStruct::operator=(const zPexStruct &src){
  if( this == &src ) return *this;
  if( zVecSizeNC( &src ) <= 0 ){
    _free();
    return *this;
  }
  zPexStruct tmp( src.dim() );
  zVecCopyNC( const_cast<zPex>(&src), &tmp );
  tmp.moveto( *this );
  return *this;
}
inline zPexStruct &zPexStruct::operator=(zPexStruct &&src) noexcept{
  if( this != &src ) src.moveto( *this );
  return *this;
}
inline zPexStruct operator+(const zPexStruct &p1, const zPexStruct &p2){
  _zPexStructCheck( p1, "operator+" );
  _zPexStructCheck( p2, "operator+" );
  return _zPexStructTakeOver( zPexAdd( const_cast<zPex>(&p1), const_cast<zPex>(&p2) ) );
}
inline zPexStruct operator-(const zPexStruct &p1, const zPexStruct &p2){
  _zPexStructCheck( p1, "operator-" );
  _zPexStructCheck( p2, "operator-" );
  return _zPexStructTakeOver( zPexSub( const_cast<zPex>(&p1), const_cast<zPex>(&p2) ) );
}
inline zPexStruct operator*(const zPexStruct &p1, const zPexStruct &p2){
  _zPexStructCheck( p1, "operator*" );
  _zPexStructCheck( p2, "operator*" );
  return _zPexStructTakeOver( zPexMul( const_cast<zPex>(&p1), const_cast<zPex>(&p2) ) );
}
inline zPexStruct &zPexStruct::operator+=(const zPexStruct &p){
  _zPexStructCheck( p, "operator+=" );
  if( zVecSizeNC( this ) <= 0 ) return *this = p;
  if( dim() < p.dim() ) return *this = *this + p;
  zPexAddDRC( this, const_cast<zPex>(&p) );
  zPexRegulate( this );
  return *this;
}
inline zPexStruct &zPexStruct::operator-=(const zPexStruct &p){
  _zPexStructCheck( p, "operator-=" );
  if( zVecSizeNC( this ) <= 0 ){
    *this = p;
    zVecRevNCDRC( this );
    return *this;
  }
  if( dim() < p.dim() ) return *this = *this - p;
  zPexSubDRC( this, const_cast<zPex>(&p) );
  zPexRegulate( this );
  return *this;
}
inline void _zPexStructCheckDiv(double k, const char *op){
  if( k == 0 )
    throw zm::zero_division( std::string( "zPexStruct::" ) + op + ": division by zero" );
}
inline zPexStruct &zPexStruct::operator*=(double k){
  _zPexStructCheck( *this, "operator*=" );
  zVecMulNCDRC( this, k );
  zPexRegulate( this );
  return *this;
}
inline zPexStruct &zPexStruct::operator/=(double k){
  _zPexStructCheck( *this, "operator/=" );
  _zPexStructCheckDiv( k, "operator/=" );
  zVecDivNCDRC( this, k );
  return *this;
}
inline zPexStruct operator-(const zPexStruct &p){
  _zPexStructCheck( p, "operator-" );
  zPexStruct ret( p.dim() );
  zVecRevNC( const_cast<zPex>(&p), &ret );
  return ret;
}
inline zPexStruct operator*(const zPexStruct &p, double k){
  _zPexStructCheck( p, "operator*" );
  zPexStruct ret( p.dim() );
  zVecMulNC( const_cast<zPex>(&p), k, &ret );
  zPexRegulate( &ret );
  return ret;
}
inline zPexStruct operator*(double k, const zPexStruct &p){ return p * k; }
inline zPexStruct operator/(const zPexStruct &p, double k){
  _zPexStructCheck( p, "operator/" );
  _zPexStructCheckDiv( k, "operator/" );
  zPexStruct ret( p.dim() );
  zVecDivNC( const_cast<zPex>(&p), k, &ret );
  return ret;
}
inline bool operator==(const zPexStruct &p1, const zPexStruct &p2){ return zPexMatch( const_cast<zPex>(&p1), const_cast<zPex>(&p2) ); }
inline bool operator!=(const zPexStruct &p1, const zPexStruct &p2){ return !( p1 == p2 ); }
inline int zPexStruct::dim() const { return zPexDim( this ); }
inline zPex zPexStruct::copy(zPex dest) const { return zPexCopy( const_cast<zPex>(this), dest ); }
inline zPex zPexStruct::copyArray(int _dim, const double array[]){ return zPexCopyArray( array, _dim, this ); }
inline zPex zPexStruct::clone() const { return zPexClone( const_cast<zPex>(this) ); }
template<typename... Args> inline zPex zPexStruct::setCoeffList(Args... args){ return zm::vec::setElemList( this, args... ) ? this : NULL; }
inline zPex zPexStruct::regulate(){ return zPexRegulate( this ); }
inline bool zPexStruct::div(const zPex f, zPex *q, zPex *r) const { return zPexDiv( const_cast<zPex>(this), f, q, r ); }
inline zPex zPexStruct::modulo(double a, zPex p) const { return zPexModulo( const_cast<zPex>(this), a, p ); }
inline zPex zPexStruct::diff() const { return zPexDiff( const_cast<zPex>(this) ); }
inline zPex zPexStruct::intg() const { return zPexIntg( const_cast<zPex>(this) ); }
inline double zPexStruct::val(double arg) const { return zPexVal( const_cast<zPex>(this), arg ); }
inline zComplex zPexStruct::val(const zComplex &arg) const {
  zComplex c;
  zPexCVal( const_cast<zPex>(this), &arg, &c );
  return c;
}
inline double zPexStruct::diffVal(int _dim, double arg) const { return zPexDiffVal( const_cast<zPex>(this), _dim, arg ); }
inline bool zPexStruct::equal(const zPexStruct &p, double tol) const { return zPexEqual( const_cast<zPex>(this), const_cast<zPex>(&p), tol ); }
inline void zPexStruct::fprint(FILE *fp) const { zPexFPrint( fp, const_cast<zPex>(this) ); }
inline char *zPexStruct::exprSPrint(char *str, int size, char c) const { return zPexExprSPrint( str, size, const_cast<zPex>(this), c ); }
inline int zPexStruct::exprFPrint(FILE *fp, char c) const { return zPexExprFPrint( fp, const_cast<zPex>(this), c ); }
inline int zPexStruct::exprXFPrint(FILE *fp) const { return zPexExprXFPrint( fp, const_cast<zPex>(this) ); }

/* C++ aliases */
namespace zm { namespace pex {
inline zPex alloc(int dim){ return zPexAlloc( dim ); }
inline zPex cloneArray(const double array[], int dim){ return zPexCloneArray( array, dim ); }
template<typename... Args> inline zPex createList(Args... args){ return static_cast<zPex>( zm::vec::createList( args... ) ); }
inline zPex fromZTK(ZTK *ztk){ return zPexFromZTK( ztk ); }
inline zPex fscan(FILE *fp){ return zPexFScan( fp ); }
inline zPex scan(){ return zPexScan(); }
inline zPex expand(const zVec factor){ return zPexExpand( factor ); }
inline zPex expand(const zCVec factor){ return zPexCExpand( factor ); }
} } /* namespace zm::pex */
#endif /* __cplusplus */

#include <zm/zm_pex_eq.h> /* polynomial equation solver */

#endif /* __ZM_PEX_H__ */
