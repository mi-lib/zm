#include <zm/zm_graph.h>

typedef struct{
  int id;
  double x, y;
  bool check;
} node_data_t;
typedef struct{
  double cost;
} edge_data_t;
ZEDA_DEF_GRAPH_CLASS( node_t, edge_t, node_data_t, edge_data_t );

double cost(zGraphEdge *edge, void *util){ return ((edge_t *)edge)->data.cost; }

double h_manhattan(zGraphNode *node, zGraphNode *goal, void *util)
{
  return fabs( ((node_t *)node)->data.x - ((node_t *)goal)->data.x ) + fabs( ((node_t *)node)->data.y - ((node_t *)goal)->data.y );
}

/* graph */

typedef struct{
  int n1, n2;
  double cost;
} arc_t;

node_t *find_node(zGraph *graph, int id)
{
  node_t *node;

  zGraphForEachNode( graph, node_t, node )
    if( node->data.id == id ) return node;
  return NULL;
}

/* create nodes with identifiers from 1 to n and connect them. */
bool create_graph(zGraph *graph, bool directed, int n, const arc_t *arc, int na)
{
  node_t *node;
  edge_t *edge;
  int i;

  zGraphInit( graph, directed, NULL, NULL );
  for( i=1; i<=n; i++ ){
    if( !( node = zGraphAddNode( graph, node_t ) ) ) return false;
    node->data.id = i;
  }
  for( i=0; i<na; i++ ){
    if( !( edge = zGraphConnect( graph, edge_t, find_node( graph, arc[i].n1 ), find_node( graph, arc[i].n2 ) ) ) ) return false;
    edge->data.cost = arc[i].cost;
  }
  return true;
}

/* check if a path is the same with the answer terminated by -1. */
bool check_path(zGraphNodePtrList *path, const int *answer)
{
  zGraphNodePtrListCell *cp;
  int i = 0;

  zListForEach( path, cp )
    if( answer[i] == -1 || ((node_t *)cp->data)->data.id != answer[i++] ) return false;
  return answer[i] == -1;
}

bool check_search(int n, const arc_t *arc, int na, bool directed, int s, int g, bool dijkstra, double cost_answer, const int *path_answer)
{
  zGraph graph;
  zGraphNodePtrList path;
  double c;
  bool ret;

  if( !create_graph( &graph, directed, n, arc, na ) ) return false;
  c = dijkstra ?
    zGraphSearchDijkstra( &graph, find_node( &graph, s ), find_node( &graph, g ), cost, NULL, &path ) :
    zGraphSearchAStar( &graph, find_node( &graph, s ), find_node( &graph, g ), cost, NULL, NULL, &path );
  ret = ( c == cost_answer || zEqual( c, cost_answer, zTOL ) ) && check_path( &path, path_answer );
  zListDestroy( zGraphNodePtrListCell, &path );
  zGraphDestroy( &graph );
  return ret;
}

static const arc_t arc1[] = {
  { 1, 2, 5 }, { 1, 3, 4 }, { 1, 4, 2 }, { 2, 3, 2 }, { 3, 4, 3 }, { 3, 5, 2 }, { 4, 5, 6 }, { 2, 6, 6 }, { 5, 6, 4 },
};
static const int path1[] = { 1, 3, 5, 6, -1 };
static const arc_t arc2[] = {
  { 1, 2, 2 }, { 1, 3, 1 }, { 1, 4, 7 }, { 2, 3, 5 }, { 2, 4, 6 }, { 2, 5, 1 }, { 3, 4, 1 }, { 4, 5, 8 },
};
static const int path2[] = { 4, 3, 1, 2, 5, -1 };
static const arc_t arc3[] = {
  { 1, 2, 10 }, { 1, 3, 10 }, { 2, 3, 10 }, { 2, 4, 8 }, { 3, 5, 10 }, { 4, 6, 8 }, { 5, 6, 10 },
};
static const int path3[] = { 1, 2, 4, 6, -1 };
static const arc_t arc4[] = {
  { 1, 2, 1 }, { 1, 3, 7 }, { 1, 4, 2 }, { 2, 5, 2 }, { 2, 6, 4 }, { 3, 6, 2 }, { 3, 7, 3 }, { 4, 7, 5 }, { 5, 6, 1 }, { 6, 8, 6 }, { 7, 8, 2 },
};
static const int path4[] = { 1, 4, 7, 8, -1 };
#define NA(arc) ( (int)( sizeof(arc) / sizeof(arc_t) ) )

void assert_dijkstra(void)
{
  zAssert( zGraphSearchDijkstra (case 1), check_search( 6, arc1, NA(arc1), false, 1, 6, true, 10, path1 ) );
  zAssert( zGraphSearchDijkstra (case 2), check_search( 5, arc2, NA(arc2), false, 4, 5, true,  5, path2 ) );
  zAssert( zGraphSearchDijkstra (case 3), check_search( 6, arc3, NA(arc3), false, 1, 6, true, 26, path3 ) );
  zAssert( zGraphSearchDijkstra (case 4), check_search( 8, arc4, NA(arc4), false, 1, 8, true,  9, path4 ) );
  zAssert( zGraphSearchAStar (without heuristic), check_search( 8, arc4, NA(arc4), false, 1, 8, false, 9, path4 ) );
}

void assert_directed(void)
{
  /* 1 -> 2 -> 3 -> 4, 1 -> 4 (cost 5), 4 -> 1 (cost 1) */
  static const arc_t arc[] = { { 1, 2, 1 }, { 2, 3, 1 }, { 3, 4, 1 }, { 1, 4, 5 }, { 4, 1, 1 } };
  static const int path_forward[] = { 1, 2, 3, 4, -1 };
  static const int path_backward[] = { 4, 1, -1 };
  static const int path_reverse[] = { 3, 4, 1, 2, -1 };
  static const int path_none[] = { -1 };
  /* in an undirected graph, 3 -> 2 goes directly */
  static const int path_undirected[] = { 3, 2, -1 };

  zAssert( zGraphSearchDijkstra (directed graph),
    check_search( 4, arc, NA(arc), true, 1, 4, true, 3, path_forward ) &&
    check_search( 4, arc, NA(arc), true, 4, 1, true, 1, path_backward ) &&
    check_search( 4, arc, NA(arc), true, 3, 2, true, 3, path_reverse ) &&
    check_search( 4, arc, NA(arc), false, 3, 2, true, 1, path_undirected ) );
  zAssert( zGraphSearchDijkstra (unreachable goal),
    check_search( 4, arc, 3, true, 4, 1, true, HUGE_VAL, path_none ) );
}

void assert_special(void)
{
  zGraph graph;
  zGraphNodePtrList path;
  static const int path_start[] = { 3, -1 };
  static const int path_unit[] = { 1, 2, 6, -1 };
  double c;
  bool result;

  create_graph( &graph, false, 6, arc1, NA(arc1) );
  c = zGraphSearchDijkstra( &graph, find_node( &graph, 3 ), find_node( &graph, 3 ), cost, NULL, &path );
  result = c == 0 && check_path( &path, path_start );
  zListDestroy( zGraphNodePtrListCell, &path );
  zAssert( zGraphSearchDijkstra (start = goal), result );
  c = zGraphSearchDijkstra( &graph, find_node( &graph, 1 ), find_node( &graph, 6 ), NULL, NULL, &path );
  result = c == 2 && check_path( &path, path_unit );
  zListDestroy( zGraphNodePtrListCell, &path );
  zAssert( zGraphSearchDijkstra (unit cost), result );
  zGraphDestroy( &graph );
}

/* maze:
 1 S   6o8o9ooooo12
   o   o o o     o
 2 o 3o5o7 o     o
   o o o   o     o
 3 1o2o4   1011oo13
             o
 4 1415oo16oo17oo18
     o   o
 5 oo19oo22ooooGo25
   o o   o       o
 6 2021  23oooooo24
   1 2 3 4 5 6 7 8
 */
void assert_astar(void)
{
  static const double xy[][2] = {
    { 1, 1 }, { 1, 3 }, { 2, 3 }, { 2, 2 }, { 3, 3 }, { 3, 2 }, { 3, 1 }, { 4, 2 }, { 4, 1 }, { 5, 1 }, { 5, 3 }, { 6, 3 }, { 8, 1 }, { 8, 3 },
    { 1, 4 }, { 2, 4 }, { 4, 4 }, { 6, 4 }, { 8, 4 }, { 2, 5 }, { 1, 6 }, { 2, 6 }, { 4, 5 }, { 4, 6 }, { 8, 6 }, { 8, 5 }, { 7, 5 },
  };
  static const arc_t arc[] = {
    { 0, 1, 2 }, { 1, 2, 1 }, { 2, 3, 1 }, { 2, 4, 1 }, { 3, 5, 1 }, { 4, 5, 1 }, { 5, 6, 1 }, { 5, 7, 1 },
    { 6, 8, 1 }, { 7, 8, 1 }, { 8, 9, 1 }, { 9,10, 2 }, { 9,12, 3 }, {12,13, 2 }, {10,11, 1 }, {13,11, 2 },
    {11,17, 1 }, {17,16, 2 }, {17,18, 2 }, {16,15, 2 }, {16,22, 1 }, {15,14, 1 }, {15,19, 1 }, {19,22, 2 },
    {19,20, 2 }, {19,21, 1 }, {22,23, 1 }, {22,26, 2 }, {23,24, 3 }, {24,25, 1 }, {26,25, 1 },
  };
  zGraph graph;
  node_t *node[27];
  edge_t *edge;
  zGraphNodePtrList path;
  zGraphNodePtrListCell *cp;
  double c1, c2;
  int i;
  bool result = true;

  zGraphInit( &graph, false, NULL, NULL );
  for( i=0; i<27; i++ ){
    node[i] = zGraphAddNode( &graph, node_t );
    node[i]->data.id = i;
    node[i]->data.x = xy[i][0];
    node[i]->data.y = xy[i][1];
  }
  for( i=0; i<NA(arc); i++ ){
    edge = zGraphConnect( &graph, edge_t, node[arc[i].n1], node[arc[i].n2] );
    edge->data.cost = arc[i].cost;
  }
  c1 = zGraphSearchAStar( &graph, node[0], node[26], cost, h_manhattan, NULL, &path );
  /* check if the path is connected and the cost is consistent */
  c2 = 0;
  zListForEach( &path, cp ){
    if( cp == zListHead(&path) ) break;
    if( !( edge = zGraphFindEdge( &graph, edge_t, cp->data, zListCellNext(cp)->data ) ) ){
      result = false;
      break;
    }
    c2 += edge->data.cost;
  }
  result = result && c1 == 17 && c2 == c1 && zListTail(&path)->data == zGraphNodeBase(node[0]) && zListHead(&path)->data == zGraphNodeBase(node[26]);
  zListDestroy( zGraphNodePtrListCell, &path );
  zGraphDestroy( &graph );
  zAssert( zGraphSearchAStar (maze), result );
}

/* a grid graph grown in the heuristic function during the search */
node_t *grid_node(zGraph *graph, double x, double y)
{
  node_t *node;

  zGraphForEachNode( graph, node_t, node )
    if( node->data.x == x && node->data.y == y ) return node;
  if( !( node = zGraphAddNode( graph, node_t ) ) ) return NULL;
  node->data.x = x;
  node->data.y = y;
  node->data.check = false;
  return node;
}

void grid_connect(zGraph *graph, node_t *n1, node_t *n2, double c)
{
  edge_t *edge;

  if( zGraphFindEdge( graph, edge_t, n1, n2 ) ) return;
  if( ( edge = zGraphConnect( graph, edge_t, n1, n2 ) ) ) edge->data.cost = c;
}

double h_grid(zGraphNode *n, zGraphNode *g, void *util)
{
  static const double d[8][2] = { { 1, 0 }, { 1, 1 }, { 0, 1 }, { -1, 1 }, { -1, 0 }, { -1, -1 }, { 0, -1 }, { 1, -1 } };
  zGraph *graph;
  node_t *node;
  double l;
  int i;

  graph = (zGraph *)util;
  node = (node_t *)n;
  l = h_manhattan( n, g, NULL );
  if( !node->data.check ){
    node->data.check = true;
    if( l < 1.0 )
      grid_connect( graph, node, (node_t *)g, l );
    else
      for( i=0; i<8; i++ )
        grid_connect( graph, node, grid_node( graph, node->data.x + d[i][0], node->data.y + d[i][1] ), fabs(d[i][0]) + fabs(d[i][1]) );
  }
  return l;
}

void assert_astar_incremental(void)
{
  zGraph graph;
  node_t *start, *goal;
  zGraphNodePtrList path;
  double c;
  bool result;

  zGraphInit( &graph, false, NULL, NULL );
  start = grid_node( &graph, 0, 0 );
  goal = grid_node( &graph, 5, 10 );
  c = zGraphSearchAStar( &graph, start, goal, cost, h_grid, &graph, &path );
  result = c == 15 && zListSize(&path) == 11 &&
    zListTail(&path)->data == zGraphNodeBase(start) && zListHead(&path)->data == zGraphNodeBase(goal);
  zListDestroy( zGraphNodePtrListCell, &path );
  zGraphDestroy( &graph );
  zAssert( zGraphSearchAStar (graph grown during the search), result );
}

int main(int argc, char *argv[])
{
  assert_dijkstra();
  assert_directed();
  assert_special();
  assert_astar();
  assert_astar_incremental();
  return EXIT_SUCCESS;
}
