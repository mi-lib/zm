#include <zm/zm_vec.h>
#include <sstream>

void assert_vec_setlist()
{
  zVec v = new zVecStruct{ 3 };
  v->setList( 1.0, 2.0, 3.0 );
  zAssert( C++::zVec (setList), (*v)[0] == 1.0 && (*v)[1] == 2.0 && (*v)[2] == 3.0 );
  delete v;
}

void assert_vec_clone()
{
  const int size = 10;
  zVec src  = new zVecStruct{size};
  zVec dest;
  src->randUniform( -10, 10 );
  dest = src->clone();
  zAssert( C++::zVec (clone), zVecMatch( src, dest ) );
  delete src;
  delete dest; /* a clone allocated by zVecClone() can be deleted */
}

void assert_vec_get_put()
{
  const int size = 10;
  zVec test_vec1 = new zVecStruct{ size };
  zVec test_vec2 = new zVecStruct{ size };
  zVec test_vec3 = new zVecStruct{ 3 };
  test_vec1->randUniform( -10, 10 );
  test_vec2->randUniform( -10, 10 );
  test_vec1->get( 2, test_vec3 );
  zAssert( C++::zVec (get), memcmp( test_vec1->buf+2, test_vec3->buf, sizeof(double)*3 ) == 0 );
  test_vec2->put( 2, test_vec3 );
  zAssert( C++::zVec (put), memcmp( test_vec2->buf+2, test_vec3->buf, sizeof(double)*3 ) == 0 );
  *test_vec2 = *test_vec1;
  test_vec2->swap( 3, 6 );
  zAssert( C++::zVec (swap), test_vec1->buf[3] == test_vec2->buf[6] && test_vec1->buf[6] == test_vec2->buf[3] );
  delete test_vec1;
  delete test_vec2;
  delete test_vec3;
}

void assert_vec_resize()
{
  const int size = 5;
  const int regsize = 3;
  const int n = 100;
  zVec src  = new zVecStruct{ size };
  zVec dest = new zVecStruct{ size };
  zVec part = new zVecStruct{ regsize };
  bool result = true;
  for(int i=0; i<n; i++ ){
    src->randUniform( -10, 10 );
    dest->resetSize();
    *dest = *src;
    src->get( 0, part );
    dest->resize( regsize );
    if( !zVecEqual( dest, part, zTOL ) ) result = false;
  }
  delete src;
  delete dest;
  delete part;
  zAssert( C++::zVec (resetSize + resize), result );
}

void assert_vec_misc()
{
  const int size = 10;
  zVec test_vec1 = new zVecStruct{ size };
  zVec test_vec2 = new zVecStruct{ size };
  double val1 = zRandF( -10, 10 );
  double val2 = zRandF( -10, 10 );
  test_vec1->setAll( val1 );
  bool result = true;
  for(int i=0; i<size; i++ )
    if( test_vec1->buf[i] != val1 ) result = false;
  zAssert( C++::zVec (setAll), result );
  test_vec1->linspace( val1, val2 );
  double dval = ( val2 - val1 ) / ( size - 1 );
  result = true;
  for(int i=1; i<size; i++ )
    if( !zIsTiny( test_vec1->buf[i] - test_vec1->buf[i-1] - dval ) ) result = false;
  zAssert( C++::zVec (linspace), result );
  delete test_vec1;
  delete test_vec2;
}

void assert_vec_shift()
{
  const int size = 10;
  const int n = 100;
  zVec src   = new zVecStruct{ size };
  zVec dest  = new zVecStruct{ size };
  zVec error = new zVecStruct{ size };
  double shift;
  bool result = true;
  for(int i=0; i<n; i++ ){
    src->randUniform( -10, 10 );
    *dest = *src;
    dest->shift( ( shift = zRandF( -10, 10 ) ) );
    zVecSub( dest, src, error );
    for(int j=0; j<error->size; j++ )
      if( !zEqual( error->buf[j], shift, zTOL ) ) result = false;
  }
  delete src;
  delete dest;
  delete error;
  zAssert( C++::zVec (shift), result );
}

/* check if val scaled into [min,max] is restored from scaled. The rounding error of scaled is
 * relative to |min|+|max|, and is amplified by 1/(max-min) in the restoration. */
bool check_scale(double val, double scaled, double min, double max)
{
  double err, tol;

  err = fabs( ( scaled - min ) / ( max - min ) - val );
  tol = zTOL * ( fabs( min ) + fabs( max ) ) / ( max - min );
  if( err <= tol ) return true;
  eprintf( "error = %g, tolerance = %g\n", err, tol );
  return false;
}

void assert_vec_scale()
{
  const int size = 10;
  const int n = 100;
  zVec min  = new zVecStruct{ size };
  zVec max  = new zVecStruct{ size };
  zVec src  = new zVecStruct{ size };
  zVec dest = new zVecStruct{ size };
  double elem_min, elem_max;
  bool result = true;
  for(int i=0; i<n; i++ ){
    min->randUniform( -10, 10 );
    max->randUniform( -10, 10 );
    for(int j=0; j<min->size; j++ )
      if( min->buf[j] > max->buf[j] )
        zSwap( double, min->buf[j], max->buf[j] );
    src->randUniform( 0, 1 );
    *dest = *src;
    dest->scale( min, max );
    for(int j=0; j<size; j++ )
      if( !check_scale( src->buf[j], dest->buf[j], min->buf[j], max->buf[j] ) ) result = false;
  }
  zAssert( C++::zVec (scale), result );
  result = true;
  for(int i=0; i<n; i++ ){
    elem_min = zRandF( -10,  0 );
    elem_max = zRandF(   0, 10 );
    src->randUniform( 0, 1 );
    *dest = *src;
    dest->scaleUniform( elem_min, elem_max );
    for(int j=0; j<size; j++ )
      if( !check_scale( src->buf[j], dest->buf[j], elem_min, elem_max ) ) result = false;
  }
  zAssert( C++::zVec (scaleUniform), result );
  delete min;
  delete max;
  delete src;
  delete dest;
}

void assert_vec_normalize()
{
  const int size = 10;
  zVec test_vec1 = new zVecStruct{ size };
  zVec test_vec2 = new zVecStruct{ size };
  test_vec1->randUniform( -10, 10 );
  double norm = test_vec1->norm();
  *test_vec2 = *test_vec1;
  test_vec2->normalize();
  zAssert( C++::zVec (normalize), zIsTiny( test_vec2->norm() - 1 ) );
  bool result = true;
  for(int i=0; i<size; i++ )
    if( !zIsTiny( test_vec1->buf[i]/test_vec2->buf[i] - norm ) ) result = false;
  zAssert( C++::zVec (norm), result );
  delete test_vec1;
  delete test_vec2;
}

void assert_vec_new_delete()
{
  double buf[] = { 1.0, 2.0, 3.0 };
  alignas(zVecStruct) char place[sizeof(zVecStruct)];
  zVec v1, v2, v3, v4;

  v1 = new zVecStruct{ 3 };
  v2 = zVecAlloc( 3 );
  v3 = new zVecStruct{ 3, buf };
  v4 = new (place) zVecStruct{ 3 };
  zAssert( C++::zVec (new), v1 && zVecSizeNC(v1) == 3 && v2 && v3 && zVecBufNC(v3) == buf &&
    (char *)v4 == place && zVecSizeNC(v4) == 3 );
  zVecFree( v1 ); /* created by new, freed by zVecFree() */
  delete v2;      /* created by zVecAlloc(), freed by delete */
  delete v3;      /* the borrowed buffer is not freed */
  v4->~zVecStruct();
  zAssert( C++::zVec (delete), buf[0] == 1.0 && buf[2] == 3.0 );
}

void assert_vec_operator()
{
  const int size = 10;
  zVecStruct a{ size }, b{ size }, c{ size }, d{ size }, e{ size }, zero{ size };
  double buf[size], copy[size];
  double *p;
  bool result;
  int i;

  a.randUniform( -10, 10 );
  b.randUniform( -10, 10 );
  c.randUniform( -10, 10 );
  zero.zero();
  for( i=0; i<size; i++ ) copy[i] = buf[i] = zRandF( -10, 10 );
  zVecStruct v1 = a + b;
  zVecAdd( &a, &b, &e );
  zAssert( C++::zVecStruct (+), v1 == e );
  zVecStruct v2 = a - b;
  zVecSub( &a, &b, &e );
  zAssert( C++::zVecStruct (-), v2 == e );
  zVecStruct v3 = -a;
  zVecRev( &a, &e );
  zAssert( C++::zVecStruct (unary -), v3 == e );
  zVecMul( &a, 2.5, &e );
  zAssert( C++::zVecStruct (* scalar), a * 2.5 == e && 2.5 * a == e );
  zVecDiv( &a, 2.5, &e );
  zAssert( C++::zVecStruct (/ scalar), a / 2.5 == e );
  /* rvalues */
  zVecAdd( &a, &b, &d ); zVecAddDRC( &d, &c );
  zAssert( C++::zVecStruct (rvalue +), ( a + b ) + c == d && c + ( a + b ) == d && ( a + b ) + ( c + zero ) == d );
  zVecAdd( &b, &c, &d ); zVecSub( &a, &d, &d );
  result = a - ( b + c ) == d;
  zVecSub( &a, &b, &d ); zVecSubDRC( &d, &c );
  zAssert( C++::zVecStruct (rvalue -), result && ( a - b ) - c == d && ( a - b ) - ( c - zero ) == d );
  zVecAdd( &a, &b, &d );
  result = -( a + b ) == -d;
  zVecMulDRC( &d, 2 );
  result = result && ( a + b ) * 2 == d && 2 * ( a + b ) == d;
  zVecDivDRC( &d, 4 );
  zAssert( C++::zVecStruct (rvalue scalar), result && ( a + b ) / 2 == d );
  /* a borrowed rvalue is not overwritten */
  zVecCopyArray( buf, size, &d );
  zVecAddDRC( &d, &a );
  result = zVecStruct{ size, buf } + a == d && a + zVecStruct{ size, buf } == d;
  zVecCopyArray( buf, size, &e );
  zVecSub( &a, &e, &e );
  result = result && a - zVecStruct{ size, buf } == e;
  zAssert( C++::zVecStruct (borrowed rvalue), result && memcmp( buf, copy, sizeof(buf) ) == 0 );
  /* compound assignments */
  zVecCopy( &a, &d );
  d += b; d -= c; d *= 3; d /= 2;
  zVecAdd( &a, &b, &e ); zVecSubDRC( &e, &c ); zVecMulDRC( &e, 3 ); zVecDivDRC( &e, 2 );
  zAssert( C++::zVecStruct (compound), d == e );
  /* assignments */
  zVecStruct x, y, z{ size }, u{ size, buf };
  x = a;
  result = x == a && x.buf != a.buf && zArrayIsAllocated( &x );
  p = v1.buf;
  y = std::move( v1 );
  result = result && y.buf == p && v1.mode == ZEDA_ARRAY_NONE && v1.buf == NULL;
  p = z.buf;
  z = a + b;
  result = result && z.buf == p && z == y;
  u = a - b;
  result = result && u.buf == buf && u == v2 && zArrayIsBorrowed( &u );
  zVecStruct t = std::move( y );
  result = result && t.buf != NULL && y.buf == NULL && t == z;
  x = x;
  zAssert( C++::zVecStruct (assignment), result && x == a );
  /* exact match */
  zVecStruct m{ 2 }, n{ 2 }, o{ 3 };
  m[0] = 0.0; m[1] = 1.0; n[0] = -0.0; n[1] = 1.0; o.zero();
  result = m == n && !( m != n );
  n[1] = 1.0 + 1.0e-15;
  zAssert( C++::zVecStruct (== and !=), result && m != n && m != o );
}

void assert_vec_operator_except()
{
  zVecStruct a{ 3 }, b{ 4 }, c{ 3 };
  int count_size = 0, count_zero = 0;

  a.zero(); b.zero(); c.zero();
  try{ a + b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a - b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ ( a + c ) + b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a += b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a -= b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a = b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a = b + b; } catch( zm::size_mismatch & ){ count_size++; }
  try{ a / 0; } catch( zm::zero_division & ){ count_zero++; }
  try{ ( a + c ) / -0.0; } catch( zm::zero_division & ){ count_zero++; }
  try{ a /= 0; } catch( zm::zero_division & ){ count_zero++; }
  zAssert( C++::zVecStruct (exceptions), count_size == 7 && count_zero == 3 && a.size == 3 );
}

void assert_vec_const()
{
  zVecStruct a{ 4 };
  zVecStruct b{ 2 };
  int im;

  a.setList( 3.0, -4.0, 1.0, 2.0 );
  const zVecStruct &c = a;
  zVec d = c.clone();
  c.get( 1, &b );
  zAssert( C++::zVecStruct (const methods),
    c[1] == -4.0 && c.elemMax( &im ) == 3.0 && im == 0 && c.elemMin() == -4.0 && c.elemAbsMax() == 4.0 &&
    c.elemAbsMin() == 1.0 && c.elemSum() == 2.0 && c.elemMean() == 0.5 && c.elemVar() > 0 &&
    c.isIncluded( 1.0 ) && !c.isTol() && c.isFinite() && c.sqrNorm() == 30.0 && zIsTiny( c.norm() - sqrt(30.0) ) &&
    zVecMatch( d, &a ) && b[0] == -4.0 && b[1] == 1.0 );
  delete d;
}

void assert_except()
{
  bool result_size = false, result_zero = false, result_std = false;

  try{ throw zm::size_mismatch( "size mismatch" ); }
  catch( zm::size_mismatch &e ){ result_size = strcmp( e.what(), "size mismatch" ) == 0; }
  try{ throw zm::zero_division( "zero division" ); }
  catch( std::domain_error &e ){ result_zero = strcmp( e.what(), "zero division" ) == 0; }
  try{ throw zm::size_mismatch( "size mismatch" ); }
  catch( std::exception & ){ result_std = true; }
  zAssert( C++::zm::size_mismatch + zm::zero_division, result_size && result_zero && result_std );
}

void assert_vec_ostream()
{
  double buf[] = { 1.0, -2.5, 3.0 };
  const zVecStruct v{ 3, buf };
  zVecStruct w{ 4 }, e;
  std::ostringstream stream;

  w.resize( 2 );
  w.zero();
  stream << &v << &w << &e;
  zAssert( C++::zVec (operator<<), stream.str() == "3 ( 1, -2.5, 3 )\n2/4 ( 0, 0 )\n0 ( )\n" );
}

int main()
{
  assert_vec_setlist();
  assert_vec_clone();
  assert_vec_get_put();
  assert_vec_resize();
  assert_vec_misc();
  assert_vec_shift();
  assert_vec_scale();
  assert_vec_normalize();
  assert_vec_new_delete();
  assert_vec_operator();
  assert_vec_operator_except();
  assert_vec_const();
  assert_except();
  assert_vec_ostream();
  return 0;
}
