/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec_array - vector array class.
 */

#ifndef __ZM_VEC_ARRAY_H__
#define __ZM_VEC_ARRAY_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zVecArray
 * \brief array of vectors.
 *
 * zVecArray is an array of pointers to vectors. An array allocated by zVecArrayAlloc() owns the
 * vectors, while one that refers to an existing buffer of pointers by zArrayAssign() does not.
 *
 * In C++, zVecArray(dim, num) allocates \a num \a dim -dimensional vectors (see zVecArrayAlloc()),
 * and zVecArray(num, buf) refers to an existing buffer \a buf of \a num pointers to vectors. The
 * destructor frees the array by zVecArrayFree(). It throws std::invalid_argument if \a dim is not
 * positive or \a num is negative, and std::bad_alloc if it fails to allocate memory. An array can be
 * moved, but not copied. alloc() and assign() free the current vectors in advance, moveto() frees those of the destination, and
 * _free() frees the array in the same way with zVecArrayFree(). The methods that would make vectors
 * shared or lost, namely, those which add, insert, delete or set a pointer to a vector, clone an
 * array of pointers or allocate only pointers, are not available.
 */
#ifdef __cplusplus
ZEDA_DEF_ARRAY_CLASS( _zVecArray, zVec );
struct zVecArray : public _zVecArray {
  zVecArray() {}
  zVecArray(int dim, int num);
  zVecArray(int num, zVec *buf) : _zVecArray( num, buf ) {}
  zVecArray(zVecArray &&src) noexcept { src._zVecArray::moveto( *this ); }
  ~zVecArray();
  zVecArray *alloc(int dim, int num);
  void assign(int num, zVec *buf);
  void _free();
  void moveto(zVecArray *dest);
  void moveto(zVecArray &dest);
  zVec fill(zVec v);
  /* methods that would make vectors shared or lost */
  zVecArray *init() = delete;
  zVecArray *alloc(int) = delete;
  zVecArray *clone(_zVecArray *) const = delete;
  zVecArray *clone(_zVecArray &) const = delete;
  zVec *set(int, const zVec *) = delete;
  zVec *add(zVec *) = delete;
  zVec *insert(int, zVec *) = delete;
  bool expand(int) = delete;
  void _delete(int) = delete;
  bool append(_zVecArray *) = delete;
  bool append(_zVecArray &) = delete;
  void insertsort(zVec *, int (*)(void*,void*,void*), void *) = delete;
};
#else
ZEDA_DEF_ARRAY_CLASS( zVecArray, zVec );
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief allocate an array of vectors.
 *
 * zVecArrayAlloc() allocates \a num \a dim -dimensional vectors in \a array. The size and the
 * capacity of \a array are \a num.
 * \return
 * zVecArrayAlloc() returns the true value if it succeeds to allocate memory, or the false value
 * otherwise.
 */
__ZM_EXPORT bool zVecArrayAlloc(zVecArray *array, int dim, int num);

/*! \brief free an array of vectors.
 *
 * zVecArrayFree() frees an array of vectors \a array. If \a array owns the vectors, namely, if it was
 * allocated by zVecArrayAlloc(), all the vectors up to the capacity are freed regardless of the size.
 * The vectors referred to by \a array are not freed. After freed, \a array is the same with that
 * initialized by zArrayInit(), so that zVecArrayFree() can be applied again.
 */
__ZM_EXPORT void zVecArrayFree(zVecArray *array);

/*! \brief an element of a vector in an array */
#define zVecArrayElem(a,i,j) zVecElemNC( *zArrayElem(a,i), j )

/*! \brief fill an array of vectors uniformly with the same vector.
 *
 * zVecArrayFill() fills an array of vectors \a array uniformly with a vector \a v, i.e. it sets all
 * the vectors of \a array for \a v.
 * \return
 * zVecArrayFill() returns \a v if it succeeds. If the size of vectors of \a array is inconsistent
 * with \a v, the null pointer is returned.
 */
__ZM_EXPORT zVec zVecArrayFill(zVecArray *array, zVec v);

__END_DECLS

#ifdef __cplusplus
inline zVecArray::zVecArray(int dim, int num){
  if( dim < 1 || num < 0 ) throw std::invalid_argument( "zVecArray: invalid size" );
  if( !zVecArrayAlloc( this, dim, num ) ) throw std::bad_alloc();
}
inline zVecArray::~zVecArray(){ zVecArrayFree( this ); }
inline zVecArray *zVecArray::alloc(int dim, int num){ zVecArrayFree( this ); return zVecArrayAlloc( this, dim, num ) ? this : NULL; }
inline void zVecArray::assign(int num, zVec *buf){ zVecArrayFree( this ); _zVecArray::assign( num, buf ); }
inline void zVecArray::_free(){ zVecArrayFree( this ); }
inline void zVecArray::moveto(zVecArray *dest){ zVecArrayFree( dest ); _zVecArray::moveto( dest ); }
inline void zVecArray::moveto(zVecArray &dest){ moveto( &dest ); }
inline zVec zVecArray::fill(zVec v){ return zVecArrayFill( this, v ); }
#endif /* __cplusplus */

#endif /* __ZM_VEC_ARRAY_H__ */
