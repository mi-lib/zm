/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec_ring - vector ring class.
 */

#ifndef __ZM_VEC_RING_H__
#define __ZM_VEC_RING_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zVecRing
 * \brief ring buffer of vectors.
 *
 * zVecRing is a ring buffer of vectors, which always owns the vectors allocated by zVecRingAlloc().
 * The head is moved by zRingIncHead() and zRingDecHead(), and the i-th vector from the head is
 * *zRingElem(ring,i).
 *
 * In C++, zVecRing(dim, size) allocates a ring of \a size \a dim -dimensional vectors (see
 * zVecRingAlloc()), and the destructor frees it by zVecRingFree(). It throws std::invalid_argument
 * if \a dim or \a size is not positive, and std::bad_alloc if it fails to allocate memory. A ring can
 * be moved, but not copied. alloc() frees the current vectors in advance, and _free() frees the ring
 * in the same way with zVecRingFree(). get(i) returns the i-th vector from the head, or the null
 * pointer if the ring is not allocated. incHead() and decHead() move the head.
 */
#ifdef __cplusplus
ZEDA_DEF_RING_CLASS( _zVecRing, zVec );
struct zVecRing : public _zVecRing {
  zVecRing() {}
  zVecRing(int dim, int size);
  zVecRing(zVecRing &&src) noexcept;
  ~zVecRing();
  zVecRing *alloc(int dim, int size);
  void _free();
  zVec get(int i) const;
  void incHead();
  void decHead();
  zVec fill(zVec v);
  zVec cat(zVec v, const zVec c) const;
  zVec linearSum(zVec v, const zVec c) const;
};
#else
ZEDA_DEF_RING_CLASS( zVecRing, zVec );
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief allocate and free a ring of vectors.
 *
 * zVecRingAlloc() allocates a ring of vectors \a ring with \a size \a dim -dimensional vectors.
 * The vectors that \a ring has had before are not freed.
 *
 * zVecRingFree() frees \a ring and its vectors. After freed, \a ring is the same with that
 * initialized by zRingInit(), so that zVecRingFree() can be applied again.
 * \return
 * zVecRingAlloc() returns the true value if it succeeds, or the false value otherwise.
 * zVecRingFree() returns no value.
 */
__ZM_EXPORT bool zVecRingAlloc(zVecRing *ring, int dim, int size);
__ZM_EXPORT void zVecRingFree(zVecRing *ring);

/*! \brief fill a ring of vectors with the same vector.
 *
 * zVecRingFill() fills a ring of vectors \a ring uniformly with a vector \a v, namely, sets all the
 * vectors of \a ring for \a v.
 * \return
 * zVecRingFill() returns a pointer \a v if it succeeds. If the size of \a v and the vectors of \a ring
 * are different from each other, it returns the null pointer.
 */
__ZM_EXPORT zVec zVecRingFill(zVecRing *ring, zVec v);

/*! \brief linear sum of vectors in a ring.
 *
 * zVecRingCat() concatenates vectors in a ring \a ring multiplied by the corresponding elements of
 * \a c directly to a vector \a v from the head, namely:
 *   \a v = \a v + \a c1 * \a ring1 + \a c2 * \a ring2 + ...
 * The number of vectors summed up is the smaller one of the size of \a c and that of \a ring.
 *
 * zVecRingLinearSum() computes the linear sum of vectors in \a ring multiplied by the corresponding
 * elements of \a c. The result is put into \a v, namely:
 *   \a v = \a c1 * \a ring1 + \a c2 * \a ring2 + ...
 * \return
 * zVecRingCat() and zVecRingLinearSum() return the resultant vector \a v. If the sizes of \a v and
 * the vectors of \a ring are different, the null pointer is returned without changing \a v.
 */
__ZM_EXPORT zVec zVecRingCat(zVec v, const zVec c, const zVecRing *ring);
__ZM_EXPORT zVec zVecRingLinearSum(zVec v, const zVec c, const zVecRing *ring);

__END_DECLS

#ifdef __cplusplus
inline zVecRing::zVecRing(int dim, int size){
  if( dim < 1 || size < 1 ) throw std::invalid_argument( "zVecRing: invalid size" );
  if( !zVecRingAlloc( this, dim, size ) ) throw std::bad_alloc();
}
inline zVecRing::zVecRing(zVecRing &&src) noexcept {
  size = src.size; head = src.head; buf = src.buf;
  zRingInit( &src );
}
inline zVecRing::~zVecRing(){ zVecRingFree( this ); }
inline zVecRing *zVecRing::alloc(int dim, int size){ zVecRingFree( this ); return zVecRingAlloc( this, dim, size ) ? this : NULL; }
inline void zVecRing::_free(){ zVecRingFree( this ); }
inline zVec zVecRing::get(int i) const { return buf ? *zRingElem(this,i) : NULL; }
inline void zVecRing::incHead(){ zRingIncHead( this ); }
inline void zVecRing::decHead(){ zRingDecHead( this ); }
inline zVec zVecRing::fill(zVec v){ return zVecRingFill( this, v ); }
inline zVec zVecRing::cat(zVec v, const zVec c) const { return zVecRingCat( v, c, this ); }
inline zVec zVecRing::linearSum(zVec v, const zVec c) const { return zVecRingLinearSum( v, c, this ); }
#endif /* __cplusplus */

#endif /* __ZM_VEC_RING_H__ */
