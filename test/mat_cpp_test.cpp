#include <zm/zm_mat.h>
#include <sstream>

void assert_mat_new_delete()
{
  double buf[] = { 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
  alignas(zMatStruct) char place[sizeof(zMatStruct)];
  zMat m1, m2, m3, m4, m5;

  m1 = new zMatStruct{ 2, 3 };
  m2 = zMatAlloc( 2, 3 );
  m3 = new zMatStruct{ 2, 3, buf };
  m4 = new (place) zMatStruct{ 2, 3 };
  zAssert( C++::zMat (new), m1 && zMatRowSizeNC(m1) == 2 && zMatColSizeNC(m1) == 3 && m2 &&
    m3 && zMatBufNC(m3) == buf && (char *)m4 == place && zMatColSizeNC(m4) == 3 );
  m1->randUniform( -1, 1 );
  m5 = m1->clone();
  zAssert( C++::zMat (clone), m5 && zMatMatch( m1, m5 ) );
  zMatFree( m1 ); /* created by new, freed by zMatFree() */
  delete m2;      /* created by zMatAlloc(), freed by delete */
  delete m3;      /* the borrowed buffer is not freed */
  delete m5;      /* created by zMatClone(), freed by delete */
  m4->~zMatStruct();
  zAssert( C++::zMat (delete), buf[0] == 1.0 && buf[5] == 6.0 );
}

void assert_mat_operator()
{
  const int r = 4, c = 3;
  zMatStruct a{ r, c }, b{ r, c }, d{ r, c }, e{ r, c }, f{ c, 5 }, g{ r, 5 };
  zVecStruct v{ c }, w{ r };
  double buf[r*c], copy[r*c];
  double *p;
  bool result;
  int i;

  a.randUniform( -10, 10 );
  b.randUniform( -10, 10 );
  f.randUniform( -10, 10 );
  v.randUniform( -10, 10 );
  for( i=0; i<r*c; i++ ) copy[i] = buf[i] = zRandF( -10, 10 );
  zMatAdd( &a, &b, &e );
  result = a + b == e;
  zMatSub( &a, &b, &e );
  result = result && a - b == e;
  zMatRev( &a, &e );
  result = result && -a == e;
  zMatMul( &a, 2.5, &e );
  result = result && a * 2.5 == e && 2.5 * a == e;
  zMatDiv( &a, 2.5, &e );
  zAssert( C++::zMatStruct (+ - * /), result && a / 2.5 == e );
  zMulMatVec( &a, &v, &w );
  zMulMatMat( &a, &f, &g );
  zAssert( C++::zMatStruct (m*v + m*n), a * v == w && a * f == g );
  /* rvalues */
  zMatAdd( &a, &b, &d ); zMatAddDRC( &d, &b );
  result = ( a + b ) + b == d && b + ( a + b ) == d && ( a + b ) + ( b + a * 0 ) == d;
  zMatAdd( &a, &b, &d ); zMatSub( &a, &d, &d );
  result = result && a - ( a + b ) == d;
  zMatSub( &a, &b, &d ); zMatSubDRC( &d, &b );
  result = result && ( a - b ) - b == d && ( a - b ) - ( b + a * 0 ) == d;
  zMatAdd( &a, &b, &d );
  result = result && -( a + b ) == -d;
  zMatMulDRC( &d, 2 );
  result = result && ( a + b ) * 2 == d && 2 * ( a + b ) == d;
  zMatDivDRC( &d, 4 );
  zAssert( C++::zMatStruct (rvalue), result && ( a + b ) / 2 == d );
  /* a borrowed rvalue is not overwritten */
  zMatCopyArray( buf, r, c, &d );
  zMatAddDRC( &d, &a );
  result = zMatStruct{ r, c, buf } + a == d && a + zMatStruct{ r, c, buf } == d && -zMatStruct{ r, c, buf } * 1 != d;
  zAssert( C++::zMatStruct (borrowed rvalue), result && memcmp( buf, copy, sizeof(buf) ) == 0 );
  /* compound assignments */
  zMatCopy( &a, &d );
  d += b; d -= a; d *= 3; d /= 2;
  zMatAdd( &a, &b, &e ); zMatSubDRC( &e, &a ); zMatMulDRC( &e, 3 ); zMatDivDRC( &e, 2 );
  zAssert( C++::zMatStruct (compound), d == e );
  /* assignments */
  zMatStruct x, y, z{ r, c }, u{ r, c, buf }, m1 = a + b;
  x = a;
  result = x == a && x.buf != a.buf && zArray2IsAllocated( &x );
  p = m1.buf;
  y = std::move( m1 );
  result = result && y.buf == p && m1.mode == ZEDA_ARRAY_NONE && m1.buf == NULL;
  p = z.buf;
  z = a + b;
  result = result && z.buf == p && z == y;
  u = a - b;
  zMatSub( &a, &b, &e );
  result = result && u.buf == buf && u == e && zArray2IsBorrowed( &u );
  zMatStruct t = std::move( y );
  result = result && t.buf != NULL && y.buf == NULL && t == z;
  zAssert( C++::zMatStruct (assignment), result );
  /* exact match */
  zMatStruct m{ 1, 2 }, n{ 1, 2 }, o{ 2, 1 };
  m[0][0] = 0.0; m[0][1] = 1.0; n[0][0] = -0.0; n[0][1] = 1.0; o.zero();
  result = m == n && !( m != n );
  n[0][1] = 1.0 + 1.0e-15;
  zAssert( C++::zMatStruct (== and !=), result && m != n && m != o );
}

void assert_mat_operator_except()
{
  zMatStruct a{ 2, 3 }, b{ 3, 2 }, c{ 2, 3 };
  zVecStruct v{ 2 };
  int count_size = 0, count_zero = 0;

  a.zero(); b.zero(); c.zero(); v.zero();
  try{ a + b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ ( a + c ) - b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a += b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a = b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a * v; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a * c; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a / 0; } catch( zm::zero_division & ){ count_zero++; }
  try{ a /= 0; } catch( zm::zero_division & ){ count_zero++; }
  zAssert( C++::zMatStruct (exceptions), count_size == 6 && count_zero == 2 && ( b * v ).size == 3 );
}

void assert_mat_ostream()
{
  double buf[] = { 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
  zMatStruct m{ 2, 3, buf };
  std::ostringstream stream;

  stream << &m;
  zAssert( C++::zMat (operator<<), stream.str() == "(2, 3) {\n1, 2, 3\n4, 5, 6\n}\n" );
}

void assert_mat_const()
{
  zMatStruct a{ 2, 2 }, g{ 1, 1 }, t{ 2, 2 }, p{ 3, 3 };
  zVecStruct r{ 2 }, col{ 2 };
  int ir, ic;

  a.setList( 1.0, 2.0, 2.0, -5.0 );
  p.zero();
  const zMatStruct &c = a;
  zMat d = c.clone();
  c.get( 1, 1, &g );
  c.transpose( &t );
  c.getRow( 1, &r );
  c.getCol( 0, &col );
  c.put( 1, 1, &p );
  zAssert( C++::zMatStruct (const methods),
    c[1][1] == -5.0 && c.isSqr() && c.elemMax( ir, ic ) == 2.0 && c.elemMin( ir, ic ) == -5.0 && ir == 1 && ic == 1 &&
    c.elemAbsMax( ir, ic ) == 5.0 && c.elemAbsMin( ir, ic ) == 1.0 && !c.isTol() && !c.isDiag() && !c.isIdent() &&
    c.isSymmetric() && c.sqrNorm() == 34.0 && c.infNorm() == 7.0 && c.trace() == -4.0 && zIsTiny( c.norm() - sqrt(34.0) ) &&
    zMatMatch( d, &a ) && g[0][0] == -5.0 && t == a && r[0] == 2.0 && col[1] == 2.0 && p[2][2] == -5.0 );
  delete d;
}

int main()
{
  assert_mat_new_delete();
  assert_mat_ostream();
  assert_mat_operator();
  assert_mat_operator_except();
  assert_mat_const();
  return 0;
}
