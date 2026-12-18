#include <zm/zm_tensor.h>

void assert_tensor_ctor()
{
  int size[] = { 2, 3, 4 }, stride[] = { 12, 4, 1 }, bad[] = { 2, -1, 4 };
  double buf[24];
  bool result_rank = false, result_size = false;

  zTensorStruct t1;
  zAssert( C++::zTensorStruct (default), t1.mode == ZEDA_ARRAY_NONE && zTensorElemNum(&t1) == 0 );
  zTensorStruct t2{ 3, size };
  zAssert( C++::zTensorStruct (alloc), zTensorIsAllocated(&t2) && zTensorSizeIs(&t2,3,size) && zTensorAbsMax(&t2) == 0 );
  zTensorStruct t3{ 3, size, stride, buf };
  zAssert( C++::zTensorStruct (borrow), zTensorIsBorrowed(&t3) && zTensorBufNC(&t3) == buf && zTensorStride(&t3,0) == 12 );
  try{ zTensorStruct t{ -1, size }; }
  catch( std::invalid_argument & ){ result_rank = true; }
  try{ zTensorStruct t{ 3, bad }; }
  catch( std::invalid_argument & ){ result_size = true; }
  zAssert( C++::zTensorStruct (invalid), result_rank && result_size );
}

void assert_tensor_new_delete()
{
  int size[] = { 2, 3 };
  double buf[] = { 1, 2, 3, 4, 5, 6 };
  alignas(zTensorStruct) char place[sizeof(zTensorStruct)];
  zTensor t1, t2, t3, t4, t5;

  t1 = new zTensorStruct{ 2, size };
  t2 = zTensorAlloc( 2, size );
  t3 = new zTensorStruct{ 2, size, NULL, buf };
  t4 = new (place) zTensorStruct{ 2, size };
  t5 = zTensorClone( t3 );
  zAssert( C++::zTensor (new), t1 && zTensorElemNum(t1) == 6 && t2 && t3 && zTensorBufNC(t3) == buf &&
    zTensorElem2NC(t3,1,2) == 6 && (char *)t4 == place && zTensorElemNum(t4) == 6 && zTensorMatch( t3, t5 ) );
  zTensorFree( t1 ); /* created by new, freed by zTensorFree() */
  delete t2;         /* created by zTensorAlloc(), freed by delete */
  delete t3;         /* the borrowed buffer is not freed */
  t4->~zTensorStruct();
  delete t5;         /* a clone allocated by zTensorClone() can be deleted */
  zAssert( C++::zTensor (delete), buf[0] == 1 && buf[5] == 6 );
}

/* a tensor of sizes (2, 3, 4) with uniform random values. */
static zTensorStruct rand_tensor()
{
  int size[] = { 2, 3, 4 };
  zTensorStruct t{ 3, size };
  zTensorRandUniform( &t, -10, 10 );
  return t;
}

void assert_tensor_operator()
{
  int size[] = { 2, 3, 4 }, capacity[] = { 3, 4, 7 }, idx1[] = { 0, 1, 1 }, idx2[] = { 1, 2, 3 };
  zTensorStruct a = rand_tensor(), b = rand_tensor(), c = rand_tensor(), e{ 3, size };
  double buf[24], copy[24], *p;
  bool result;
  int i;

  zTensorStruct t1 = a + b;
  zTensorAdd( &a, &b, &e );
  zAssert( C++::zTensorStruct (+), t1 == e );
  zTensorStruct t2 = a - b;
  zTensorSub( &a, &b, &e );
  zAssert( C++::zTensorStruct (-), t2 == e );
  zTensorStruct t3 = -a;
  zTensorMul( &a, -1, &e );
  zAssert( C++::zTensorStruct (unary -), t3 == e );
  zTensorStruct t4 = a * 2.5;
  zTensorMul( &a, 2.5, &e );
  zAssert( C++::zTensorStruct (* scalar), t4 == e && 2.5 * a == e );
  zTensorStruct t5 = a / 4;
  zTensorDiv( &a, 4, &e );
  zAssert( C++::zTensorStruct (/ scalar), t5 == e );
  /* rvalues owning buffers are reused */
  p = t1.buf;
  zTensorStruct t6 = std::move( t1 ) + c;
  zTensorAdd( &a, &b, &e ); zTensorAddDRC( &e, &c );
  result = t6.buf == p && t6 == e && t1.mode == ZEDA_ARRAY_NONE;
  p = t2.buf;
  zTensorStruct t7 = c + std::move( t2 );
  zTensorSub( &a, &b, &e ); zTensorAddDRC( &e, &c );
  zAssert( C++::zTensorStruct (rvalue +), result && t7.buf == p && t7 == e );
  zTensorStruct t8 = a - ( b + c );
  zTensorAdd( &b, &c, &e ); zTensorSub( &a, &e, &e );
  result = t8 == e;
  zTensorStruct t9 = ( a - b ) - c;
  zTensorSub( &a, &b, &e ); zTensorSubDRC( &e, &c );
  zAssert( C++::zTensorStruct (rvalue -), result && t9 == e );
  zTensorStruct t10 = -( a * 2 ) / 4;
  zTensorMul( &a, -0.5, &e );
  zAssert( C++::zTensorStruct (rvalue scalar), zTensorEqual( &t10, &e, zTOL ) );
  /* a borrowed rvalue does not overwrite the lent buffer */
  for( i=0; i<24; i++ ) copy[i] = buf[i] = zRandF( -10, 10 );
  zTensorStruct t11 = zTensorStruct{ 3, size, NULL, buf } + a;
  zTensorStruct t12 = a - zTensorStruct{ 3, size, NULL, buf };
  zTensorStruct t13 = -zTensorStruct{ 3, size, NULL, buf } * 3;
  zTensorStruct w{ 3, size, NULL, copy };
  zTensorAdd( &w, &a, &e );
  result = t11 == e && zTensorIsAllocated( &t11 );
  zTensorSub( &a, &w, &e );
  result = result && t12 == e;
  zTensorMul( &w, -3, &e );
  result = result && t13 == e;
  for( i=0; i<24; i++ ) if( buf[i] != copy[i] ) result = false;
  zAssert( C++::zTensorStruct (borrowed rvalue), result );
  /* compound assignments */
  zTensorStruct d = rand_tensor();
  zTensorCopy( &d, &e );
  d += a; d -= b; d *= 3; d /= 2;
  zTensorAddDRC( &e, &a ); zTensorSubDRC( &e, &b ); zTensorMulDRC( &e, 3 ); zTensorDivDRC( &e, 2 );
  zAssert( C++::zTensorStruct (compound), zTensorEqual( &d, &e, zTOL ) );
  /* assignments */
  zTensorStruct f, g, h, v;
  f = a;                 /* empty <- lvalue: allocated and copied */
  result = f == a && f.buf != a.buf && zTensorIsAllocated( &f );
  p = t3.buf;
  g = std::move( t3 );   /* empty <- rvalue: taken over */
  result = result && g.buf == p && t3.mode == ZEDA_ARRAY_NONE;
  zTensorStruct k{ 3, size, NULL, buf };
  k = a;                 /* borrowed <- lvalue: copied to the lent buffer */
  result = result && k.buf == buf && buf[5] == *zTensorElemPtrNC( &a, idx1 );
  zTensorStruct m = zTensorStruct{};
  m.alloc( 3, size, capacity );
  p = m.buf;
  m = a + b;             /* allocated <- rvalue: copied with the capacities kept */
  zTensorAdd( &a, &b, &e );
  result = result && m.buf == p && m == e && zTensorCapacity( &m, 2 ) == 7;
  zTensorSelect( &m, 0, 1, &v );
  v = zTensorStruct{ 2, size + 1 };  /* view <- rvalue: copied to the borrowed sub-tensor */
  result = result && zTensorElem3NC( &m, 1, 2, 3 ) == 0 && zTensorElem3NC( &m, 0, 2, 3 ) == zTensorElem3NC( &e, 0, 2, 3 );
  h = h;                 /* self-assignment of an empty tensor */
  zAssert( C++::zTensorStruct (assignment), result && h.mode == ZEDA_ARRAY_NONE );
  /* comparison */
  zTensorStruct n;
  n = a;
  result = n == a && !( n != a );
  *zTensorElemPtrNC( &n, idx2 ) += 1.0e-12;
  zAssert( C++::zTensorStruct (== and !=), result && n != a && zTensorStruct{} == zTensorStruct{} && zTensorStruct{} != a );
}

void assert_tensor_operator_except()
{
  int s1[] = { 2, 3 }, s2[] = { 3, 2 };
  zTensorStruct a{ 2, s1 }, b{ 2, s2 }, c{ 2, s1 }, e;
  int count_size = 0, count_zero = 0;

  try{ a + b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a - b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ ( a + c ) + b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a += b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a -= b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a = b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a = b + b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a = e; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a / 0; } catch( zm::zero_division & ){ count_zero++; }
  try{ ( a + c ) / -0.0; } catch( zm::zero_division & ){ count_zero++; }
  try{ a /= 0; } catch( zm::zero_division & ){ count_zero++; }
  zAssert( C++::zTensorStruct (exceptions), count_size == 8 && count_zero == 3 && zTensorSizeIs( &a, 2, s1 ) );
}

static double elem2(const zTensorStruct &t, int i, int j){ return zTensorElem2NC( &t, i, j ); }

void assert_tensor_ring()
{
  int size[] = { 2, 3 }, capacity[] = { 4, 3 }, bad[] = { 2, -1 };
  zTensorStruct t{ 2, size }, v;
  bool result = true, result_len = false, result_rank = false, result_size = false, result_range = false;
  int i;

  zTensorRing r0;
  r0.zero();
  try{ r0.get( 0 ); } catch( std::out_of_range & ){ result_range = true; }
  zAssert( C++::zTensorRing (default), !r0.isAllocated() && r0.len() == 0 && !r0.push( t ) && !r0.get( 0, &v ) &&
    !r0.insert( 0, 0, 1, 0 ) && !r0._delete( 0, 0, 1 ) && !r0.reserve( 0, 3 ) && !r0.shrink() && !r0.resize( 2 ) && result_range );
  result_range = false;
  zTensorRing ring{ 4, 2, size, capacity };
  for( i=0; i<6; i++ ){
    zTensorSetAll( &t, i );
    if( !ring.push( t ) ) result = false;
  }
  for( i=0; i<4; i++ ){
    zTensorStruct w = ring.get( i );
    if( !zTensorIsBorrowed( &w ) || zTensorElem2NC( &w, 1, 2 ) != 5 - i ) result = false;
  }
  const zTensorRing &cr = ring;
  result = result && cr.get( 1, &v ) == &v && zTensorElem2NC( &v, 0, 0 ) == 4 && cr.len() == 4 && ring.isAllocated();
  try{ ring.get( 4 ); } catch( std::out_of_range & ){ result_range = true; }
  zAssert( C++::zTensorRing (push + get), result && result_range );
  result = ring.insert( 0, 1, 2, -1 ) && ring.get( 0 ).size[0] == 4 && elem2( ring.get( 1 ), 1, 2 ) == -1 &&
    !ring.insert( 0, 0, 1, 0 ) && ring._delete( 0, 1, 2 ) && ring.get( 0 ).size[0] == 2;
  zAssert( C++::zTensorRing (insert + delete), result );
  result = ring.reserve( 1, 5 ) && zTensorCapacity( ring.data, 2 ) == 5 && ring.shrink() && zTensorCapacity( ring.data, 2 ) == 3 &&
    elem2( ring.get( 0 ), 1, 2 ) == 5;
  zAssert( C++::zTensorRing (reserve + shrink), result );
  result = ring.resize( 2 ) && ring.len() == 2 && elem2( ring.get( 1 ), 0, 0 ) == 4;
  ring.zero();
  result = result && zTensorAbsMax( ring.data ) == 0;
  zAssert( C++::zTensorRing (resize + zero), result );
  zTensorRing moved{ std::move( ring ) };
  result = !ring.isAllocated() && moved.len() == 2;
  result = result && moved.alloc( 3, 1, size ) && moved.len() == 3 && moved.get( 0 ).rank == 1;
  moved._free();
  zAssert( C++::zTensorRing (move + alloc + free), result && !moved.isAllocated() );
  try{ zTensorRing r{ 0, 2, size }; } catch( std::invalid_argument & ){ result_len = true; }
  try{ zTensorRing r{ 1, -1, size }; } catch( std::invalid_argument & ){ result_rank = true; }
  try{ zTensorRing r{ 1, 2, bad }; } catch( std::invalid_argument & ){ result_size = true; }
  zAssert( C++::zTensorRing (invalid), result_len && result_rank && result_size );
}

int main()
{
  assert_tensor_ctor();
  assert_tensor_new_delete();
  assert_tensor_operator();
  assert_tensor_operator_except();
  assert_tensor_ring();
  return 0;
}
