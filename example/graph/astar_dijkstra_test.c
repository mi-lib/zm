#include <zm/zm_graph.h>

typedef struct{
  int id;
  double x, y;
} node_data_t;
typedef struct{
  double cost;
} edge_data_t;
ZEDA_DEF_GRAPH_CLASS( node_t, edge_t, node_data_t, edge_data_t );

double cost(zGraphEdge *edge, void *util)
{
  return ((edge_t *)edge)->data.cost;
}

double h(zGraphNode *node, zGraphNode *goal, void *util)
{
  node_data_t *d1, *d2;

  d1 = &((node_t *)node)->data;
  d2 = &((node_t *)goal)->data;
  return fabs( d1->x - d2->x ) + fabs( d1->y - d2->y ); /* manhattan distance */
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
static node_data_t maze[]={
  { 0, 1, 1 }, { 1, 1, 3 }, { 2, 2, 3 }, { 3, 2, 2 }, { 4, 3, 3 }, { 5, 3, 2 }, { 6, 3, 1 },
  { 7, 4, 2 }, { 8, 4, 1 }, { 9, 5, 1 }, {10, 5, 3 }, {11, 6, 3 }, {12, 8, 1 }, {13, 8, 3 },
  {14, 1, 4 }, {15, 2, 4 }, {16, 4, 4 }, {17, 6, 4 }, {18, 8, 4 }, {19, 2, 5 }, {20, 1, 6 },
  {21, 2, 6 }, {22, 4, 5 }, {23, 4, 6 }, {24, 8, 6 }, {25, 8, 5 }, {26, 7, 5 },
};
#define NN ( (int)( sizeof(maze)/sizeof(node_data_t) ) )

static int arc[][3]={
  { 0, 1, 2 }, { 1, 2, 1 }, { 2, 3, 1 }, { 2, 4, 1 }, { 3, 5, 1 }, { 4, 5, 1 }, { 5, 6, 1 }, { 5, 7, 1 },
  { 6, 8, 1 }, { 7, 8, 1 }, { 8, 9, 1 }, { 9,10, 2 }, { 9,12, 3 }, {12,13, 2 }, {10,11, 1 }, {13,11, 2 },
  {11,17, 1 }, {17,16, 2 }, {17,18, 2 }, {16,15, 2 }, {16,22, 1 }, {15,14, 1 }, {15,19, 1 }, {19,22, 2 },
  {19,20, 2 }, {19,21, 1 }, {22,23, 1 }, {22,26, 2 }, {23,24, 3 }, {24,25, 1 }, {26,25, 1 },
};
#define NA ( (int)( sizeof(arc)/sizeof(arc[0]) ) )

void output_path(zGraphNodePtrList *path, double c)
{
  zGraphNodePtrListCell *cp;

  zListForEach( path, cp )
    printf( " -> [%d]", ((node_t *)cp->data)->data.id );
  printf( " : cost = %g\n", c );
}

void test(bool directed)
{
  zGraph graph;
  node_t *node[NN];
  edge_t *edge;
  zGraphNodePtrList path;
  double c;
  int i, j;

  zGraphInit( &graph, directed, NULL, NULL );
  for( i=0; i<NN; i++ ){
    node[i] = zGraphAddNode( &graph, node_t );
    node[i]->data = maze[i];
  }
  for( i=0; i<NA; i++ )
    for( j=0; j<( directed ? 2 : 1 ); j++ ){ /* both directions for a directed graph */
      edge = zGraphConnect( &graph, edge_t, node[arc[i][j]], node[arc[i][1-j]] );
      edge->data.cost = arc[i][2];
    }
  printf( "%s graph (answer: 0-1-2-3/4-5-6/7-8-9-10-11-17-16-22-26 ... 17)\n", directed ? "directed" : "undirected" );
  c = zGraphSearchAStar( &graph, node[0], node[26], cost, h, NULL, &path );
  printf( " A*      " ); output_path( &path, c );
  zListDestroy( zGraphNodePtrListCell, &path );
  c = zGraphSearchDijkstra( &graph, node[0], node[26], cost, NULL, &path );
  printf( " Dijkstra" ); output_path( &path, c );
  zListDestroy( zGraphNodePtrListCell, &path );
  c = zGraphSearchDijkstra( &graph, node[0], node[26], NULL, NULL, &path );
  printf( " unit cost" ); output_path( &path, c );
  zListDestroy( zGraphNodePtrListCell, &path );
  c = zGraphSearchDijkstra( &graph, node[26], node[26], cost, NULL, &path );
  printf( " start=goal" ); output_path( &path, c );
  zListDestroy( zGraphNodePtrListCell, &path );
  /* unreachable */
  zGraphDeleteEdge( &graph, zGraphFindEdge( &graph, edge_t, node[22], node[26] ) );
  zGraphDeleteEdge( &graph, zGraphFindEdge( &graph, edge_t, node[26], node[25] ) );
  if( directed ){
    zGraphDeleteEdge( &graph, zGraphFindEdge( &graph, edge_t, node[26], node[22] ) );
    zGraphDeleteEdge( &graph, zGraphFindEdge( &graph, edge_t, node[25], node[26] ) );
  }
  c = zGraphSearchAStar( &graph, node[0], node[26], cost, h, NULL, &path );
  printf( " isolated goal" ); output_path( &path, c );
  zListDestroy( zGraphNodePtrListCell, &path );
  zGraphDestroy( &graph );
}

int main(void)
{
  test( false );
  test( true );
  return 0;
}
