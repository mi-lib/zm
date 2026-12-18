#include <zm/zm_cmat.h>
#include <sstream>

void assert_cmat_new_delete()
{
  zCMat m = new zCMatStruct{ 2, 3 };
  zCMat c;
  bool result;

  m->randUniform( -1, -1, 1, 1 );
  c = m->clone();
  result = zCMatMatch( m, c ) && zArrayIsAllocated( m ) && m->size[0] == 2 && m->size[1] == 3 && !m->isSqr();
  zCMatFree( c ); /* a clone allocated by zCMatClone() can be freed */
  delete m;
  zCMatStruct empty;
  zAssert( C++::zCMat (new + delete + clone), result && empty.mode == ZEDA_ARRAY_NONE );
}

void assert_cmat_operator()
{
  const zComplex z{ 1, 3 };
  zCMatStruct m1{ 2, 3 }, m2{ 2, 3 }, m3{ 3, 2 }, e{ 2, 3 }, ep{ 2, 2 }, w, m;
  zCVecStruct v{ 3 }, ev{ 2 };
  zComplex buf[6];
  bool result;

  m1.randUniform( -1, -1, 1, 1 );
  m2.randUniform( -1, -1, 1, 1 );
  m3.randUniform( -1, -1, 1, 1 );
  v.randUniform( -1, -1, 1, 1 );
  m = m1 + m2;
  zCMatAdd( &m1, &m2, &e );
  zAssert( C++::zCMat (binary +), m == e && zArrayIsAllocated( &m ) && ( m1 + m2 ) + m1 == e + m1 );
  zCMatSub( &m1, &m2, &e );
  zAssert( C++::zCMat (binary -), m1 - m2 == e && m1 - ( m2 + m1 ) == m1 - ( m1 + m2 ) );
  zCMatRev( &m1, &e );
  zAssert( C++::zCMat (unary -), -m1 == e && -( m1 + m2 ) == -m1 - m2 );
  zCMatMul( &m1, 2.5, &e );
  result = m1 * 2.5 == e && 2.5 * m1 == e;
  zCMatDiv( &m1, 4, &e );
  result = result && m1 / 4 == e;
  zCMatCMul( &m1, &z, &e );
  result = result && m1 * z == e && z * m1 == e;
  zCMatCDiv( &m1, &z, &e );
  zAssert( C++::zCMat (* and / by scalar), result && m1 / z == e );
  w = m1;
  w += m2; w -= m2; w *= z; w /= z; w *= 3.0; w /= 3.0;
  zAssert( C++::zCMat (compound assignments), w.equal( m1 ) && w.buf != m1.buf );
  zCMulMatVec( &m1, &v, &ev );
  zCMulMatMat( &m1, &m3, &ep );
  zAssert( C++::zCMat (products), m1 * v == ev && m1 * m3 == ep );
  zCMatStruct u( 2, 3, buf );
  u = m1 + m2;
  zAssert( C++::zCMat (assignment to borrowed), zArrayIsBorrowed( &u ) && u.buf == buf && u == m1 + m2 );
  zMatStruct r{ 2, 2 };
  r.setList( 1.0, 2.0, 3.0, 4.0 );
  zCMatStruct cr{ r };
  result = cr.isSqr() && cr[0][1] == zComplex{ 2, 0 } && cr[1][0] == zComplex{ 3, 0 };
  zAssert( C++::zCMat (from zMat), result );
}

void assert_cmat_operator_except()
{
  zCMatStruct m1{ 2, 3 }, m2{ 3, 2 };
  zCVecStruct v{ 2 };
  bool result_add = false, result_assign = false, result_mulv = false, result_mulm = false, result_div = false, result_cdiv = false;

  try{ m1 + m2; } catch( zm::size_mismatch & ){ result_add = true; }
  try{ m1 = m2; } catch( zm::size_mismatch & ){ result_assign = true; }
  try{ m1 * v; } catch( zm::size_mismatch & ){ result_mulv = true; }
  try{ m1 * m1; } catch( zm::size_mismatch & ){ result_mulm = true; }
  try{ m1 /= 0.0; } catch( zm::zero_division & ){ result_div = true; }
  try{ m1 / zComplex{ 0, 0 }; } catch( zm::zero_division & ){ result_cdiv = true; }
  zAssert( C++::zCMat (exceptions), result_add && result_assign && result_mulv && result_mulm && result_div && result_cdiv );
}

void assert_cmat_equal()
{
  zCMatStruct m1{ 2, 2 }, m2{ 2, 2 }, z{ 2, 2 };

  m1.randUniform( -1, -1, 1, 1 );
  m2 = m1;
  m2[1][1].im += 1.0e-14;
  z.zero();
  z[0][0] = zComplex{ -0.0, 0 };
  zCMatStruct zz{ 2, 2 };
  zz.zero();
  zAssert( C++::zCMat (== and !=), m1 == m1 && m1 != m2 && !( m1 == m2 ) && z == zz );
  zCMatStruct m3{ 2, 3 };
  zAssert( C++::zCMat (equal), m1.equal( m2 ) && !m1.equal( m2, 1.0e-16 ) && !m1.equal( m3 ) );
}

void assert_cmat_const()
{
  zCMatStruct mm{ 2, 3 };
  zCVecStruct r{ 3 }, c{ 2 };
  bool result;

  mm.randUniform( -1, -1, 1, 1 );
  const zCMatStruct &m = mm;
  result = m.getRow( 1, &r ) == &r && r[2] == m[1][2] && m.getCol( 2, &c ) == &c && c[0] == m[0][2] && !m.isTol() && !m.isSqr();
  mm.putRow( 0, &r );
  mm.putCol( 0, &c );
  result = result && m[0][1] == r[1] && m[1][0] == c[1];
  zAssert( C++::zCMat (const methods + put), result );
}

void assert_cmat_ostream()
{
  zCMatStruct m{ 2, 2 };
  std::ostringstream os;

  m[0][0] = zComplex{ 1, -2 }; m[0][1] = zComplex{ 0, 1 };
  m[1][0] = zComplex{ 3, 0 };  m[1][1] = zComplex{ 0, 0 };
  const zCMatStruct &cm = m;
  os << &cm;
  zAssert( C++::zCMat (operator<<), os.str() == "(2, 2) {\n1-2i, i\n3, 0\n}\n" );
}

int main()
{
  zRandInit();
  assert_cmat_new_delete();
  assert_cmat_operator();
  assert_cmat_operator_except();
  assert_cmat_equal();
  assert_cmat_const();
  assert_cmat_ostream();
  return 0;
}
