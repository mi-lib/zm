#include <zm/zm_cvec.h>
#include <sstream>

static zCVecStruct cvec_make(int size, const zComplex z[])
{
  zCVecStruct v{ size };
  for(int i=0; i<size; i++ ) v[i] = z[i];
  return v;
}

void assert_cvec_new_delete()
{
  zCVec v = new zCVecStruct{ 4 };
  zCVec c;
  bool result;

  v->randUniform( -1, -1, 1, 1 );
  c = v->clone();
  result = zCVecMatch( v, c ) && zArrayIsAllocated( v ) && v->size == 4;
  zCVecFree( c ); /* a clone allocated by zCVecClone() can be freed */
  delete v;
  zCVecStruct empty;
  zAssert( C++::zCVec (new + delete + clone), result && empty.mode == ZEDA_ARRAY_NONE && empty.size == 0 );
}

void assert_cvec_operator()
{
  const zComplex a[] = { { 1, 2 }, { -3, 0.5 }, { 0, -1 } };
  const zComplex b[] = { { 0.5, -1 }, { 2, 2 }, { -4, 3 } };
  const zComplex z{ 2, -1 };
  zCVecStruct v1 = cvec_make( 3, a ), v2 = cvec_make( 3, b ), v, w{ 3 }, e{ 3 };
  zComplex buf[3];
  bool result = true;
  int i;

  v = v1 + v2;
  for( i=0; i<3; i++ )
    if( v[i] != zComplex{ a[i].re + b[i].re, a[i].im + b[i].im } ) result = false;
  zAssert( C++::zCVec (binary +), result && zArrayIsAllocated( &v ) );
  zCVecSub( &v1, &v2, &e );
  zAssert( C++::zCVec (binary -), v1 - v2 == e && ( v1 + v2 ) - v2 == v1 + v2 - v2 && v1 - ( v2 + v1 ) == v1 - ( v1 + v2 ) );
  zCVecRev( &v1, &e );
  zAssert( C++::zCVec (unary -), -v1 == e && -( v1 + v2 ) == -v1 - v2 );
  zCVecMul( &v1, 2.5, &e );
  result = v1 * 2.5 == e && 2.5 * v1 == e;
  zCVecDiv( &v1, 4, &e );
  result = result && v1 / 4 == e;
  zCVecCMul( &v1, &z, &e );
  result = result && v1 * z == e && z * v1 == e;
  zCVecCDiv( &v1, &z, &e );
  zAssert( C++::zCVec (* and / by scalar), result && v1 / z == e );
  w = v1;
  w += v2; w -= v2; w *= z; w /= z; w *= 3.0; w /= 3.0;
  zAssert( C++::zCVec (compound assignments), w.equal( v1 ) && w.buf != v1.buf );
  zCVecStruct u( 3, buf );
  u = v1 + v2;
  zAssert( C++::zCVec (assignment to borrowed), zArrayIsBorrowed( &u ) && u.buf == buf && u == v1 + v2 );
  zVecStruct r{ 3 };
  r.setList( 1.0, -2.0, 3.0 );
  zCVecStruct cr{ r };
  result = cr.size == 3 && cr[0] == zComplex{ 1, 0 } && cr[1] == zComplex{ -2, 0 } && cr[2] == zComplex{ 3, 0 };
  zAssert( C++::zCVec (from zVec), result );
}

void assert_cvec_operator_except()
{
  zCVecStruct v1{ 2 }, v2{ 3 }, v3{ 3 };
  bool result_add = false, result_sub = false, result_assign = false, result_div = false, result_cdiv = false, result_inner = false;

  try{ v1 + v2; } catch( zm::size_mismatch & ){ result_add = true; }
  try{ v1 -= v2; } catch( zm::size_mismatch & ){ result_sub = true; }
  try{ v1 = v2; } catch( zm::size_mismatch & ){ result_assign = true; }
  try{ v2 / 0.0; } catch( zm::zero_division & ){ result_div = true; }
  try{ v2 /= zComplex{ 0, 0 }; } catch( zm::zero_division & ){ result_cdiv = true; }
  try{ v1.innerProd( v2 ); } catch( zm::size_mismatch & ){ result_inner = true; }
  zAssert( C++::zCVec (exceptions), result_add && result_sub && result_assign && result_div && result_cdiv && result_inner );
}

void assert_cvec_equal()
{
  const zComplex a[] = { { 1, 2 }, { -3, 0.5 } };
  const zComplex b[] = { { 1, 2 + 1.0e-14 }, { -3, 0.5 } };
  const zComplex c[] = { { -0.0, 0 }, { 0, -0.0 } };
  zCVecStruct v1 = cvec_make( 2, a ), v2 = cvec_make( 2, b ), z1 = cvec_make( 2, c ), z2{ 2 };

  z2.zero();
  zAssert( C++::zCVec (== and !=), v1 == v1 && v1 != v2 && !( v1 == v2 ) && z1 == z2 && v1 != zCVecStruct{ 3 } );
  zAssert( C++::zCVec (equal), v1.equal( v2 ) && !v1.equal( v2, 1.0e-15 ) && !v1.equal( zCVecStruct{ 3 } ) );
}

void assert_cvec_const()
{
  const zComplex a[] = { { 3, 4 }, { 0, 0 } };
  const zComplex b[] = { { 1, -1 }, { 2, 0 } };
  const zComplex p[] = { { 1, 2 }, { 1, -2 }, { 3, 0 }, { 3, 0 } };
  const zCVecStruct v = cvec_make( 2, a ), w = cvec_make( 2, b );
  zCVecStruct n = cvec_make( 2, a ), q = cvec_make( 4, p );
  zComplex ip, ipc;
  bool result;

  zCVecInnerProd( const_cast<zCVec>(&v), const_cast<zCVec>(&w), &ipc );
  ip = v.innerProd( w );
  n.normalize();
  result = v.sqrNorm() == 25 && v.norm() == 5 && ip == ipc && !v.isTol() && zCVecStruct{ 2 }.zero()->isTol() &&
    v.isIncluded( zComplex{ 3, 4 } ) && !v.isIncluded( zComplex{ 3, -4 } ) && v.conjIsIncluded( zComplex{ 3, -4 } ) &&
    v[0] == zComplex{ 3, 4 } && zIsTiny( n.norm() - 1 ) && q.conjPair( zTOL ) == &q;
  zAssert( C++::zCVec (const methods), result );
}

void assert_cvec_ostream()
{
  const zComplex a[] = { { 1, -2 }, { 0, 1 }, { 3, 0 } };
  const zCVecStruct v = cvec_make( 3, a );
  zCVecStruct w{ 4 }, e;
  std::ostringstream os;

  w.resize( 2 );
  w.zero();
  os << &v << &w << &e;
  zAssert( C++::zCVec (operator<<), os.str() == "3 ( 1-2i, i, 3 )\n2/4 ( 0, 0 )\n0 ( )\n" );
}

int main()
{
  zRandInit();
  assert_cvec_new_delete();
  assert_cvec_operator();
  assert_cvec_operator_except();
  assert_cvec_equal();
  assert_cvec_const();
  assert_cvec_ostream();
  return 0;
}
