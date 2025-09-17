#include <algorithm>
#include <ctime>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <stdlib.h>
#include <math.h>
#include <string>
#include <iostream>
#include <sstream>
#include <vector>
#include <fstream>
#include "graph.h"
#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <GenEigsSolver.h>
#include <SymEigsSolver.h>
#include <MatOp/SparseSymMatProd.h>
#include <random>
#include <stack>
#include <stdio.h>
#include <stdint.h>
#include <unordered_map>

using namespace std;
using namespace Eigen;
using namespace Spectra;

#define EdgeSeparator SEPARATOR /**< Token used to separate strings and ints */

/**************************************************************
 **                       Constructors                       **
 **************************************************************/

Graph::Graph( bool directed)
{
    _nodes      = 0;
    _nEdges     = NULL;
    _edges      = NULL;
    __edges__   = NULL;

    _directed   = directed;
}


Graph::Graph( const Graph & g )
{

    _nodes     = g._nodes;
    _nEdges    = new int[ _nodes ];
    _edges     = new int * [ _nodes ];

    int total_edges = 0; //Total edges is used to create a contiguous block of memory

    for ( int i = 0; i < _nodes; i++ )
    {
        _nEdges[ i ]    = g._nEdges[ i ];
        total_edges    += _nEdges[ i ];
    }

    __edges__ = new int[ total_edges ];

    total_edges = 0;
    for ( int i = 0; i < _nodes; i++ )
    {
        this->_edges[ i ] = __edges__ + total_edges; //Setting the pointers to the list of edges to the right place
        for ( int j = 0; j < _nEdges[ i ]; j++ ) //Copying the edges
        {
            this->_edges[ i ][ j ] = g._edges[ i ][ j ];
        }
        total_edges += _nEdges[ i ];
    }

    _directed  = g._directed;

}


Graph::Graph( const Graph & g , double s ) //Create a graph by sampling from graph g by sampling probability s.
{

	for ( int i = 0; i < g._nodes; i++ )
	{
		_nodeIDtoint[i] = i;
		_inttonodeID[i] = i;
	}

	std::list< Edge > le;
	for ( int i = 0; i < g._nodes; i++ )
   {
	   for ( int j = 0; j < g._nEdges[ i ]; j++ ) //Copying the edges
	   {
		   if (g._edges[ i ][ j ] > i && ((double( rand() ) / RAND_MAX) < s))
		   {
			   Edge e; e.u = i; e.v = g._edges[ i ][ j ];
			   le.push_back( e );
		   }
	   }
   }

	createGraph(g._nodes, le);

	le.clear();
}


Graph::Graph( const Graph & g , double s, double t) //Create a graph by sampling from graph g by sampling probability s.
{
	
	std::list< Edge > le;
	int nodesize = 0;
	for ( int i = 0; i < g._nodes; i++ )
	{
		if((double( rand() ) / RAND_MAX) < t)
		{
			_nodeIDtoint[i] = nodesize;
			_inttonodeID[nodesize] = i;
			nodesize += 1;
		}	
	}
	int iID = 0;
	int jID = 0;
	
	cout << "+++" << endl;
	for ( int i = 0; i < g._nodes; i++ )
   	{
	
		if(_nodeIDtoint.find(i) != _nodeIDtoint.end())
		{  
			for ( int j = 0; j < g._nEdges[ i ]; j++ ) //Copying the edges
			{		
				if (g._edges[ i ][ j ] > i && ((double( rand() ) / RAND_MAX) < s) && _nodeIDtoint.find(g._edges[ i ][ j ]) != _nodeIDtoint.end())				
				{		   
					Edge e; e.u = _nodeIDtoint[i]; e.v = _nodeIDtoint[g._edges[ i ][ j ]];
					le.push_back( e );
				}
			}
		}
	}
	cout << "+++ " << _nodeIDtoint.size() <<  endl;
	createGraph(_nodeIDtoint.size(), le);

	le.clear();
}


void Graph::createGraph( int nodes, list< Edge > & le )
{
    initialize( nodes );
    for ( list< Edge >::iterator it = le.begin(); it != le.end(); ++it ) //Calculating the number of neighbors of each node
    {
        _nEdges[ it->u ]++;
        if ( !_directed )
        {
            _nEdges[ it->v ]++;
        }
    }

    //Create a contiguous memory buffer for storing the edges
    long long size = 0;
    for ( int i = 0; i < nodes; i++ )
    {
        size += _nEdges[ i ];
    }
    __edges__ = new int[ size ];
    size = 0;
    for ( int i = 0; i < nodes; i++ )
    {
        _edges[ i ] = __edges__ + size;
        size += _nEdges[ i ];
    }

    //Read for the second time: writing edges: No need for try-catch block. File exists unless user deleted it...
    int * pos = new int[ nodes ]; //How many edges have been added for each node
    for ( int i = 0; i < nodes; i++ )
    {
        pos[ i ] = 0;
    }

    for ( list< Edge >::iterator it = le.begin(); it != le.end(); ++it ) //Writing the edges
    {
        int u = it->u, v = it->v;
        _edges[ u ][ pos[ u ]++ ] = v;
        if ( ! _directed )
        {
            _edges[ v ][ pos[ v ]++ ] = u;
        }
    }

   for ( int i = 0; i < _nodes; i++ ) //Sort the neighbors to simplify search in the future
    {
        if ( _nEdges[ i ] > 0 )
        {
        	random_shuffle( _edges[ i ], _edges[ i ] + _nEdges[ i ] );
        	//sort( _edges[ i ], _edges[ i ] + _nEdges[ i ] );
        }
    }

    delete [] pos;
}


Graph::~Graph()
{
    if ( _nodes > 0 )
    {
        delete [] __edges__;
        delete [] _edges;
        delete [] _nEdges;
    }
}


void Graph::initialize( int n )
{
    _nodes     = n;
    _nEdges    = new int[ n ];
    _edges     = new int * [ n ];

    for ( int i = 0; i < n; i++ )
    {
        _nEdges[ i ]   = 0;
        _edges[ i ]    = NULL;
    }
    _directed   = false;
}

/**************************************************************
 **                      Getters/Setters                     **
 **************************************************************/

std::map<int , int> Graph::getnodeIDtoint()
{
	return _nodeIDtoint;
}


std::map<int , int> Graph::getinttonodeID()
{
	return _inttonodeID;
}


int Graph::getNEdges()
{
    int ret = 0;
    for ( int i = 0; i < _nodes; i++ )
    {
        ret += _nEdges[ i ];
    }
    if ( _directed ) //If it is not a directed graph, then it means that each edge was counted twice
    {
        return ret;
    }
    return ret/2;
}


int Graph::getNNodes()
{
    return _nodes;
}


int Graph::getNNeighbors( int index )
{
    if ( index >= _nodes )
    {
        return 0;
    }
    return _nEdges[ index ];
}


int* Graph::getNeighbors( int index )
{
    if ( index >= _nodes )
    {
        return NULL;
    }
    return _edges[ index ];
}


bool Graph::isDirected()
{
    return _directed;
}


bool Graph::edgeExists( int u, int v ) //O( logN )
{
    if ( _nEdges[ u ] == 0 || _nEdges[ v ] == 0 ) return false;
    int pos = binary_search( _nEdges[ u ], _edges[ u ], v );
    if ( pos < 0 || pos >= _nodes )
    {
        cout << __FILE__ << " " << __LINE__ << endl;
        throw SEGFAULT;
    }
    return _edges[ u ][ pos ] == v;
}

/**************************************************************
 **                    Eigen/Centrality                      **
 **************************************************************/

typedef Eigen::Triplet<int> T;

Eigen::SparseMatrix<double> Graph::getCCSAdjacency(){
vector<T> tripletList;
tripletList.reserve(getNEdges());
//Obtain the edges and loop trough them
for (int i = 0; i < _nodes ; i++){
    for(int j = 0; j< _nEdges[i]; j++){
        tripletList.push_back(T(i,_edges[i][j],1));
    }
}
Eigen::SparseMatrix<double> mat(getNNodes(),getNNodes());
mat.setFromTriplets(tripletList.begin(), tripletList.end());
return(mat);
}


vector<pair<double,int>> Graph::getCentralities(string str){
    vector<pair<double,int>> centralities;

	if(str.compare("ev") == 0){
		Eigen::SparseMatrix<double> m = getCCSAdjacency();
	    // Construct matrix operation object using the wrapper class SparseSymMatProd
	    Spectra::SparseSymMatProd<double> op(m);
	    // Construct eigen solver object, requesting the largest eigenvalue
	    Spectra::SymEigsSolver< double, LARGEST_MAGN, Spectra::SparseSymMatProd<double>>  eigs(&op, 1, 3);    
		// Initialize and compute
	    eigs.init();
	    int nconv = eigs.compute();
	    // Retrieve results
	    Eigen::VectorXcd centrality;
	    if(eigs.info() == SUCCESSFUL){
	        centrality = eigs.eigenvectors().col(0);
	        for(int i = 0;i < centrality.size(); i++){
	        	centralities.push_back(make_pair(abs(centrality[i].real()),i));
	        }
	    }}
	 if(str.compare("deg") == 0){
		for( int i =0; i < _nodes ; i++){
			centralities.push_back(make_pair( _nEdges[i],i));
		}

	}
//    if(str.compare("pagerank") == 0){
//        //We use the adjacency matrix for computations
//        Eigen::SparseMatrix<double> m = getCCSAdjacency();
//        int n = _nodes;
//        double p = 0.85;
//        double tol = 1e-4;
//        vector<double> s(n);
//        vector<double> t(n);
//        fill(t.begin(),t.end(),1/n);
//
//        //we obtain the rowsums from the adjacency matrix
//        int r = m * VectorXd::Ones(m.cols());
//        double temp;
//        //We update t and use s to compare with previous value and check convergence
//        do{
//         s = t;
//         //Update the values of t
//         for(int j =0; j < n; j++){
//             if(r[j]==0){
//                 t[j] = 1/n;
//             }else{
//             temp = 0;
//             //we iterate through the jth column to compute A[,j]'* S/deg
//             for (SparseMatrix<double>::InnerIterator it(m,j); it; ++it){
//                temp += it.value()*s[it.row()]/r[it.row()];}
//             t[j] = p/n + (1-p)*temp;
//             }
//             //jth row dot product with
//         }
//        }while( l2_norm(s - t) > tol )
//        //Now populate the centralities with the elements of t
//         for( int i =0; i < _nodes ; i++){
//            centralities.push_back(make_pair( t[i],i));
//        }
//
//    }
    return(centralities);
}


// The full SPECTRE algorithm
set<Match, CompareMatches> Graph::SPECTRE(Graph& g, int k, int w, string typeStr, int r, float frac, int maxIt) {
    // Get the centrality scores
    vector< pair<double, int> > C1 = getCentralities(typeStr);
    vector< pair<double, int> > C2 = g.getCentralities(typeStr);
    set<Match, CompareMatches> M, A;
    
    // cout << "Centralities computed." << endl;

    // Select the noisy seeds
    list<Match> A0 = SelectSeeds(g, k, w, C1, C2);
    
    cout << "---------- Seeds selected." << endl;
    
    int numIts = 0;
    
    // Continue until the matching has grown to a fraction frac of the total number of nodes in the smaller network.
    while( numIts < maxIt && M.size() <= min( getNNodes()*frac, g.getNNodes()*frac ) ) {
        // Build and expand the seed set
        A = BuildAndExpand(r, g, A0);
        cout << "---------- Expanded." << endl;
        
        // Percolate and grow the matching A
        M = Percolate(g, A, C1, C2);
        cout << "---------- Percolated." << endl;
        
        // Set M to be the new A0, and repeat.
        A0.clear();
        A0 = list<Match>(M.begin(), M.end());
        numIts++;
    }
    
    A0.clear();
    A.clear();
    C1.clear();
    C2.clear();
    return M;
}

// For sorting the pairs, which is done in increasing centrality scores
bool sortAsc(pair<double,int> a, pair<double,int> b) { return a.first < b.first; };

/*
 INPUTS:
 k      - number of top seeds to use
 w      - window size
 C1, C2 - list of centrality scores for each network
 */
list<Match> Graph::SelectSeeds(Graph & g, int k, int w, vector< pair<double, int> > C1, vector< pair<double, int> > C2) {
    // For storing the noisy seed set
    list<Match> A0;
    list<Match>::iterator it = A0.begin();
    
    // For storing the indices of the nodes with the top k centrality scores
    int* sC1 = new int[k];
    int* sC2 = new int[k];
    
    // For the list
    int start, end;
    
    // Sort the centrality vectors by value (not index)
    sort( C1.begin(), C1.end(), sortAsc );
    sort( C2.begin(), C2.end(), sortAsc );
    
    
    // Pop the top k values off the back of the min heap, and store the indices
    for( int i = 0; i < k; i++ ) {
        sC1[i] = C1.back().second;
        sC2[i] = C2.back().second;
        // cout << sC1[i] << "\t" << C1.back().first << "\t ; " << sC2[i] << "\t"<< C2.back().first << endl;
        C1.pop_back();
        C2.pop_back();
    }
    
    // Make the noisy seed set by pairing up the top k centrality nodes in a window of size w
    for( int i = 0; i < k; i++ ) {
        if( i >= w ) {
            start = i - w;
        }
        else {
            start = 0;
        }
        if( i + w <= k - 1 ) {
            end = i + w;
        }
        else {
            end = k - 1;
        }
        //cout << "s: " << start << " e: " << end << endl;
        for( int j = start; j <= end; j++ ) {
            Match M = { sC1[i], sC2[j] };
            //cout << sC1[i] << ", " << sC2[j] << endl;
            it = A0.insert(it, M );
        }
    }
    
    // Check the number of correct pairs present
    int correct = 0;
    int wrong = 0;
    
    for( list<Match>::iterator it = A0.begin(); it != A0.end(); it++ ) {
        if( it->lnode == it->rnode ) {
            correct++;
        }
        else {
            wrong++;
        }
    }
    
    cout << correct << " correct pairs, " << wrong << " wrong pairs." << endl;
    
    // Reverse the list, so it is in decreasing order of centrality
    A0.reverse();
    C1.clear();
    C2.clear();
    delete[] sC1;
    delete[] sC2;
    return A0;
}


set<Match, CompareMatches> Graph::BuildAndExpand(int r, Graph & g, list<Match> A0) {
    // The perfect matching that will be returned
    set<Match, CompareMatches> A;
    
    // To track the scores of the pairs
    set<Match, CompareMatches> score;
    unordered_map<uint64_t, int> score_map;
    
    // To keep track of which nodes have been matched
    vector<bool> leftMatched( getNNodes() );
    vector<bool> rightMatched( g.getNNodes() );
    
    // For cleaning out the scores
    const int MAX_THRESHOLD = 500000000;
    
    // Build the new perfect seed set based on the noisy seed set A0
    cout << "Spreading marks..." << endl;
    for ( list<Match>::iterator it = A0.begin(); it != A0.end(); it++ ) {
        // Add the marks from every pair to all of their neighbors
        addMarks(it->lnode, it->rnode, g, score, score_map, leftMatched, rightMatched);
    }
    
    // Confidently expand the seed set
    cout << "Confidently expanding..." << endl;
    while( score.begin()->value >= r && score.size() > 0 ) {
        set<Match, CompareMatches>::iterator it = score.begin();
        // If neither node in the pair is matched, match it. Otherwise, delete the pair.
        if( leftMatched[it->lnode] == false && rightMatched[it->rnode] == false ) {
            doMatch(it, A, g, score, leftMatched, rightMatched);
            addMarks(it->lnode, it->rnode, g, score, score_map, leftMatched, rightMatched);
        }
        else if( it != score.end() ) {
            score.erase(it);
        }
        // Clean out the scores
        if( A.size() % 10000 == 0 || score.size() > MAX_THRESHOLD ) {
            cleanScores(score, leftMatched, rightMatched);
        }
    }
    
    // Display how many matches were correct and incorrect
//    map<int , int> rinttonodeID = g.getinttonodeID();
//    int correct = 0, wrong = 0;
//    for( std::set<Match, CompareMatches>::iterator it = A.begin(); it != A.end(); it++ ) {
//        if( it->lnode == it->rnode ) {
//            correct++;
//        }
//        else {
//            wrong++;
//        }
//    }
//    cout << "Base Correct: " << correct << " Wrong: " << wrong << endl;

    score_map.clear();
    score.clear();
    leftMatched.clear();
    rightMatched.clear();
    return A;
}


uint64_t Graph::matchID( int l, int r ) {
    uint64_t ID = (uint64_t(l) << 32) + r;
    return ID;
}


void Graph::undoMatchID( uint64_t ID, int& l, int& r ) {
    r = (int)ID;
    l = ID >> 32;
}


void Graph::doMatch(set<Match, CompareMatches>::iterator it, set<Match, CompareMatches>& M, Graph& g, set<Match, CompareMatches>& score, vector<bool>& leftMatched, vector<bool>& rightMatched) {
    int left_node = it->lnode;
    int right_node = it->rnode;

    // If they have not been matched, match them and spread marks
    if( !leftMatched[left_node] && !rightMatched[right_node] ) {
        Match m = { left_node, right_node, 1 };
        M.insert(m);
        leftMatched[left_node] = true;
        rightMatched[right_node] = true;
        //cout << "Matched " << left_node << " to " << right_node << endl;
    }
    score.erase(it);
}


void Graph::cleanScores(set<Match, CompareMatches>& score, vector<bool>& leftMatched, vector<bool>& rightMatched) {
    cout << "Cleaning scores... |S| = " << score.size() << endl;
    // Loop through score, and remove any pairs that have been matched
    set<Match, CompareMatches>::iterator it = score.begin();
    while( it != score.end() ) {
        if( leftMatched[it->lnode] || rightMatched[it->rnode] ) {
            it = score.erase(it);
        }
        else {
            it++;
        }
    }
    cout << "Cleaned, |S| = " << score.size() << endl;
}


void Graph::addMarks(int left_node, int right_node, Graph& g, set<Match, CompareMatches>& score, unordered_map<uint64_t, int>& score_map, vector<bool>& leftMatched, vector<bool>& rightMatched) {
    uint64_t ID;
    int lprime, rprime;

    for( int i = 0; i < _nEdges[left_node]; i++ ) {
        lprime = _edges[left_node][i];
        // Only loop through the neighbours if this node isn't already matched
        if( !leftMatched[ lprime ] ) {
            for( int j = 0; j < g._nEdges[right_node]; j++ ) {
                rprime = g._edges[right_node][j];
                // Ensure neither node we're considering is matched
                if( !rightMatched[ rprime ] ) {
                    // Hash the match
                    ID = matchID( lprime, rprime );
                    
                    // If the pair doesn't exist, add it
                    if( score_map[ID] == 0 ) {
                        score_map[ID] = 1;
                        Match m = { lprime, rprime, 1 };
                        score.insert(m);
                    }
                    // Pair exists, add 1 to score
                    else {
                        int val = score_map[ID];
                        Match m = { lprime, rprime, val };
                        set<Match, CompareMatches>::iterator it = score.find(m);
                        //it->value++;
                        if(it != score.end())
                            score.erase(it);
                        score_map[ID]++;
                        m.value = val + 1;
                        score.insert(m);
                    }
                }
            }
        }
    }
    //cout << "|S| = " << score.size() << endl;
}


set<Match, CompareMatches> Graph::Percolate(Graph & g, set<Match, CompareMatches> A, vector< pair<double, int> >& C1, vector< pair<double, int> >& C2) {
    // The perfect matching after percolation
    set<Match, CompareMatches> M;
    
    // To track which nodes have been added to A
    unordered_map<uint64_t, bool> Z;
    
    // To track the scores of the pairs
    set<Match, CompareMatches> score;
    unordered_map<uint64_t, int> score_map;
    
    // To keep track of which nodes have been matched
    vector<bool> leftMatched( getNNodes() );
    vector<bool> rightMatched( g.getNNodes() );
    
    // For cleaning out the scores
    const int MAX_THRESHOLD = 500000000;
    
    // Variables within the loop
    int maxVal, minDiff, diff;
    uint64_t ID;
    
    // Repeat until we have exhausted all possible pairs
    while( A.size() > 0 ) {
        // Spread marks from A
        cout << "Spreading marks..." << endl;
        for ( set<Match, CompareMatches>::iterator it = A.begin(); it != A.end(); it++ ) {
            // Add the marks from every pair to all of their neighbors
            addMarks(it->lnode, it->rnode, g, score, score_map, leftMatched, rightMatched);
            Z[ matchID( it->lnode, it->rnode ) ] = true;
        }
        A.clear();

        // Match highest-scoring pairs and spread marks
        cout << "Matching..." << endl;
        while( score.begin()->value >= 2 ) {
            set<Match, CompareMatches>::iterator it = score.begin();
            // Only continue if this pair has no matched nodes
            if( leftMatched[it->lnode] || rightMatched[it->rnode] ) {
                score.erase(it);
            }
            else {
                // If there are at least two pairs with the highest score, go through them to pick the one with the smallest centrality difference
                maxVal = it->value;

                if( score.size() > 1 && next(it)->value == maxVal ) {
                    set<Match, CompareMatches>::iterator itTie = it;
                    minDiff = abs( C1[it->lnode].first - C2[it->rnode].first );
                    itTie++;
                    diff = minDiff;
                    
                    while( itTie->value == maxVal && minDiff > 0 ) {
                        if( (leftMatched[itTie->lnode] || rightMatched[itTie->rnode]) && itTie != score.end() ) {
                            itTie = score.erase(itTie);
                        }
                        else {
                            diff = abs( C1[itTie->lnode].first - C2[itTie->rnode].first );
                            // Check if the difference here is lower
                            if( diff < minDiff ) {
                                it = itTie;
                                minDiff = diff;
                            }
                            itTie++;
                        }
                    }
                }
                // Match the selected node
                doMatch(it, M, g, score, leftMatched, rightMatched);
                
                // If we haven't used it already, spread marks
                ID = matchID( it->lnode, it->rnode );
                if( Z[ID] == false ) {
                    addMarks(it->lnode, it->rnode, g, score, score_map, leftMatched, rightMatched);
                    Z[ID] = true;
                }
                
                // Clean out the scores
                if( M.size() % 10000 == 0 || score.size() > MAX_THRESHOLD ) {
                    cleanScores(score, leftMatched, rightMatched);
                }
            }
        }
        
        // Expand the set, by considering pairs of matched nodes.
        cout << "Rebuilding..." << endl;
        for ( set<Match, CompareMatches>::iterator it = M.begin(); it != M.end(); it++ ) {
            int left_node = it->lnode;
            int right_node = it->rnode;
            
            for( int i = 0; i < _nEdges[left_node]; i++ ) {
                // Only loop through the neighbours if this node isn't already matched
                if( !leftMatched[ _edges[ left_node ][i] ] ) {
                    for( int j = 0; j < g._nEdges[right_node]; j++ ) {
                        // Ensure neither node we're considering is matched
                        if( !rightMatched[ g._edges[ right_node ][j] ] ) {
                            // Hash the match
                            ID = matchID( _edges[left_node][i], g._edges[right_node][j] );
                            
                            // If we haven't used it already, add it to A
                            if( Z[ID] == false ) {
                                Match m = { _edges[left_node][i], g._edges[right_node][j], 1 };
                                A.insert(m);
                            }
                        }
                    }
                }
            }
        }
    }
    
    // Display how many matches were correct and incorrect
//    map<int , int> rinttonodeID = g.getinttonodeID();
//    int correct = 0, wrong = 0;
//    for( std::set<Match, CompareMatches>::iterator it = M.begin(); it != M.end(); it++ ) {
//        if( it->lnode == it->rnode ) {
//            correct++;
//        }
//        else {
//            wrong++;
//        }
//    }
//     cout << "Base Correct: " << correct << " Wrong: " << wrong << endl;
    
    score_map.clear();
    score.clear();
    leftMatched.clear();
    rightMatched.clear();
    return M;
}

/**************************************************************
 **                    Utility Functions                     **
 *************************************************************/

bool matchCompareUnique(Match lhs, Match rhs) {
    if(lhs.value == rhs.value)
    {
        if(lhs.lnode == rhs.lnode)
        {
            return (lhs.rnode == rhs.rnode);
        }
        return (lhs.lnode == rhs.lnode);
    }
    else
    {
        return lhs.value == rhs.value;
    }
}


bool matchCompareSort(Match lhs, Match rhs) {
    if(lhs.value == rhs.value)
    {
        if(lhs.lnode == rhs.lnode)
        {
            return (lhs.rnode > rhs.rnode);
        }
        return (lhs.lnode > rhs.lnode);
    }
    else
    {
        return lhs.value > rhs.value;
    }
}


std::string Graph::createMatchID( int i, int j )
{
    std::stringstream sstm;
    sstm << i << "$" << j;
    return sstm.str();
}


void Graph::untokenizeMatchID( std::string str, int & first, int & second )
{
    std::string ES = EdgeSeparator;
    int index = str.find( ES );
    first  = atoi(str.substr( 0, index ).c_str());
    if ( index != -1 )
        second = atoi(str.substr( index + ES.size() ).c_str());
}


double Graph::compareGraph( const Graph & g ) //O( M )
{
    //Compare two graphs according to the existence (or not) of an edge in both graphs
    
    int total_size = 0, total_match = 0;
    int * it_this, * it_g;
    
    for ( int u = 0; u < _nodes; u++ ) //O( M )
    {
        it_this = _edges[ u ];
        it_g    = g._edges[ u ];
        
        total_size += ( _nEdges[ u ] + g._nEdges[ u ] );
        
        //The neighbors of both graphs are sorted, so we can perform a matching in linear time
        while ( it_this != _edges[ u ] + _nEdges[ u ] && it_g != g._edges[ u ] + g._nEdges[ u ] )
        {
            if ( *it_this < *it_g )
            {
                it_this++;
            }
            else if ( *it_this > *it_g )
            {
                it_g++;
            }
            else
            {
                it_this++; it_g++;
                total_match += 2;
            }
        }
    }
    
    if ( total_size == 0 ) return 1.; //If there is no edge in both graphs, then it means that they match exactly, as they have the same number of neighbors
    
    return double( total_match ) / double( total_size ) ;
}


void Graph::readGraph( string filename )
{
    int u, v, n;
    
    if ( __edges__ != 0 ) //If the graph has been already constructed, avoid a memory leak
    {
        cout << __FILE__ << " " << __LINE__ << endl;
        throw ALLOC_EXCEPTION;
    }
    
    ifstream file;
    
    try
    {
        //Read for the first time: discover number of edges
        file.open( filename.c_str() );
        file >> n; //Read the number of nodes
        
        initialize( n ); //Initialize the graph with its correct size
        
        while ( file >> u >> v )
        {
            _nEdges[ u ]++;
            if ( !_directed )
            {
                _nEdges[ v ]++;
            }
        }
        file.close();
    }
    catch(...)
    {
        cout << "Problem reading the graph file: " << __FILE__ << " " << __LINE__ << endl;
        return;
    }
    
    //Create a contiguous memory buffer for storing the edges
    int size = 0;
    for ( int i = 0; i < n; i++ )
    {
        size += _nEdges[ i ];
    }
    __edges__ = new int[ size ];
    size = 0;
    for ( int i = 0; i < n; i++ )
    {
        _edges[ i ] = __edges__ + size;
        size += _nEdges[ i ];
    }
    
    //Read for the second time: writing edges: No need for try-catch block. File exists unless user deleted it...
    int * it = new int[ n ]; //How many edges have been added for each node
    for ( int i = 0; i < n; i++ )
    {
        it[ i ] = 0;
    }
    
    file.open( filename.c_str() );
    file >> n;
    while ( file >> u >> v )
    {
        _edges[ u ][ it[ u ]++ ] = v;
        if ( !_directed ) //If it is not a directed graph, add the opposite edge too
        {
            _edges[ v ][ it[ v ]++ ] = u;
        }
    }
    file.close();
    
    for ( int i = 0; i < _nodes; i++ ) //Sort the neighbors to simplify search in the future
    {
        if ( _nEdges[ i ] > 0 )
            sort( _edges[ i ], _edges[ i ] + _nEdges[ i ] );
    }
    
    delete [] it;
}

void Graph::writeGraph( string output_file )
{
    ofstream output( output_file.c_str() );
    output << _nodes << endl; //Output number of nodes
    for ( int i = 0; i < _nodes; i++ )
    {
        for ( int j = 0; j < _nEdges[ i ]; j++ )
        {
            if ( i > _edges[ i ][ j ] ) //Prints each edge only once
                continue;
            output << i << " " << _edges[ i ][ j ] << endl;
        }
    }
    output.close();
}


void Graph::display_time(const char *str) {
  time_t rawtime;
  time ( &rawtime );
  cerr << str << ": " << ctime (&rawtime);
}


std::string Graph::retrieveString( char* buf ) {

    size_t len = 0;
    while (buf[ len ] != '\0')
    {
        len++;
    }
    return string( buf, len );
}

/**************************************************************
 **                   Matching Algorithms                    **
 *************************************************************/

std::set<Match, CompareMatches> Graph::pgm(Graph & g, std::list< Match> & seed, int r, bool flag)
{
	std::set<Match, CompareMatches> matches;
	std::map< std::string, int> score_map;
	std::multiset<Match, CompareMatches> scores;
	std::set<int> leftNodes;
	std::set<int> rightNodes;
	std::map<int , int> rinttonodeID = g.getinttonodeID();

	seed.sort(matchCompareSort);
	seed.unique(matchCompareUnique);

	if(flag)
	{
		for ( list< Match >::iterator it = seed.begin(); it != seed.end(); ++it )
		{
			leftNodes.insert(it->lnode); rightNodes.insert(it->rnode);
			Match m; m.lnode = it->lnode; m.rnode = it->rnode;m.value = 1;
			matches.insert(m);
		}
	}
	int state = 0;
	for ( list< Match >::iterator it = seed.begin(); it != seed.end(); ++it )
	{
		//cout << "seed" << endl;
		if (state % 10000 == 0)	
			cout << state << endl;
		state++;
		int left_node = it->lnode;
		int right_node = it->rnode;

		for(int i=0; i < _nEdges[ left_node ]; i++)
		{
			for(int j = 0; j < g._nEdges[right_node];j++)
			{
				if(leftNodes.find(_edges[ left_node ][i]) == leftNodes.end() && rightNodes.find(g._edges[ right_node ][j]) == rightNodes.end())
				{
					std::string ID = createMatchID(_edges[ left_node ][i], g._edges[ right_node ][j]);
					if(score_map.find(ID) == score_map.end())
					{
						score_map[ID] = 1;
						Match m;m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = 1;
						scores.insert(m);
					}
					else
					{
						int val = score_map[ID];
						Match m;m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = val;
						std::set<Match, CompareMatches>::iterator it = scores.find(m);
						if(it != scores.end())
							scores.erase(it);
						score_map[ID] = val + 1;
						val += 1;
						m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = val;
						scores.insert(m);
					}
				}
			}
		}
	}
	cout << "Done with the seeds!" << endl;
	int c=0;
	int w = 0;
	while(( scores.begin()->value > r) && (scores.size() > 0))
	{

		//cout << matches.size() << endl;		
		std::set<Match, CompareMatches>::iterator it = scores.begin();
		int left_node = it->lnode;
		int right_node = it->rnode;
		if(leftNodes.find(left_node ) == leftNodes.end() && rightNodes.find(right_node) == rightNodes.end())
		{
			Match m; m.lnode = it->lnode; m.rnode = it->rnode;m.value = 1;
			matches.insert(m);
			/*if(it->lnode == it->rnode)
			{
				cout << "correct: " << c << endl;
				c++;
			}	
			else
			{				
				cout << "wrong: " << w << endl;
				w++;	
			}*/
				
			leftNodes.insert(it->lnode);
			rightNodes.insert(it->rnode);

			for(int i=0; i < _nEdges[ left_node ]; i++)
			{
				for(int j = 0; j < g._nEdges[right_node];j++)
				{
					if(leftNodes.find(_edges[ left_node ][i]) == leftNodes.end() && rightNodes.find(g._edges[ right_node ][j]) == rightNodes.end())
					{
						std::string ID = createMatchID(_edges[ left_node ][i], g._edges[ right_node ][j]);
						if(score_map.find(ID) == score_map.end())
						{
							score_map[ID] = 1;
							Match m;m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = 1;
							scores.insert(m);
						}
						else
						{
							int val = score_map[ID];
							Match m;m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = val;
							std::set<Match, CompareMatches>::iterator it = scores.find(m);
							if(it != scores.end())
								scores.erase(it);
							score_map[ID] = val + 1;
							val += 1;
							m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = val;
							scores.insert(m);
						}
					}
				}
			}
		}
		scores.erase(it);

		if(matches.size() % 10000 == 0)
		{

			int correct = 0, wrong = 0;
			for (std::set<Match, CompareMatches>::iterator it = matches.begin(); it != matches.end(); ++it )
			{
				if(_inttonodeID[it->lnode] == rinttonodeID[it->rnode])
				{
					correct++;
				}
				else
				{
					wrong++;
				}
			}
			cout << "Base Correct: " << correct << " Wrong: " << wrong << endl;
		}
	}

	score_map.clear();
	scores.clear();
	leftNodes.clear();
	rightNodes.clear();
	return matches;
}

std::set<Match, CompareMatches> Graph::expandWhenStuck(Graph & g, std::list< Match> & seed, int r, bool flag, int push_level, int push_size)
{
	std::set<Match, CompareMatches> matches;
	std::map< std::string, int> score_map;
	std::multiset<Match, CompareMatches> scores;
	std::set<int> leftNodes;
	std::set<int> rightNodes;
	std::set<std::string> seedcheck;
	seed.sort(matchCompareSort);
	seed.unique(matchCompareUnique);
	ofstream output;
	int matchSize = 0;
	int counter = 0;
	int push = 0;
	bool tie_break = true;
	bool score_flag = true;

	std::map<int , int> rinttonodeID = g.getinttonodeID();


	if(flag)
	{
		for ( list< Match >::iterator it = seed.begin(); it != seed.end(); ++it )
		{
			Match m; m.lnode = it->lnode; m.rnode = it->rnode;m.value = 1;
			matches.insert(m);
			leftNodes.insert(it->lnode);
			rightNodes.insert(it->rnode);
		}
		matchSize = matches.size();
	}

	while(seed.size() > 0 && push < push_level)
	{
		int cnt_seed = 0;		
		for ( list< Match >::iterator it = seed.begin(); it != seed.end(); ++it )
		{
			if(cnt_seed%20000 == 0)
			{
				cout << cnt_seed << " noisy!" << endl;
			}
			cnt_seed++;
			int left_node = it->lnode;
			int right_node = it->rnode;
			std::string ID = createMatchID(left_node, right_node);
			if(seedcheck.find(ID) == seedcheck.end())
			{
				seedcheck.insert(ID);
				counter++;
				for(int i=0; i < _nEdges[ left_node ]; i++)
				{
					for(int j = 0; j < g._nEdges[right_node];j++)
					{
						if(leftNodes.find(_edges[ left_node ][i]) == leftNodes.end() && rightNodes.find(g._edges[ right_node ][j]) == rightNodes.end())
						{
							std::string ID = createMatchID(_edges[ left_node ][i], g._edges[ right_node ][j]);
							if(score_map.find(ID) == score_map.end())
							{
								score_map[ID] = 1;
								if(score_flag)
								{
									Match m;m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = 1;
									scores.insert(m);
								}
							}
							else
							{
								int val = score_map[ID];
								Match m;m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = val;
								std::set<Match, CompareMatches>::iterator it = scores.find(m);
								if(it != scores.end())
									scores.erase(it);
								val += 1;
								score_map[ID] = val;
								m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = val;
								scores.insert(m);
							}
						}
					}
				}
			}
		}
		seed.clear();
		int old_size = 0;
		bool stopFlag = true;
		bool printFlag = true;
		while((scores.begin()->value > r) && scores.size() > 0 && matches.size() < 200000000)
		{
			if(printFlag)
			{
				cout << "-----" << endl;
				printFlag = false;
			}
			bool beginFlag = true;
			std::set<Match, CompareMatches>::iterator it = scores.begin();
			while(beginFlag && scores.size() > 0)
			{
				if(leftNodes.find(it->lnode) == leftNodes.end() && rightNodes.find(it->rnode) == rightNodes.end())
				{
					beginFlag = false;
				}
				else
				{
					if(it != scores.end())
						it = scores.erase(it);
				}
			}
			if(scores.size() == 0)
			{
				break;
			}
			if(tie_break)
			{
				std::set<Match, CompareMatches>::iterator itt = scores.begin();
				int check = abs(_nEdges[ it->lnode ] - g._nEdges[ it->rnode ]);
				int rval = scores.begin()->value;
				while(itt->value == rval && check > 0)
				{
					if(leftNodes.find(itt->lnode) == leftNodes.end() && rightNodes.find(itt->rnode) == rightNodes.end())
					{
						if(abs(_nEdges[ itt->lnode ] - g._nEdges[ itt->rnode ]) < check)
						{
							check = abs(_nEdges[ itt->lnode ] - g._nEdges[ itt->rnode ]);
							it = itt;
						}
						itt++;
					}
					else
					{
						if(itt != scores.end())
						{
							itt = scores.erase(itt);
							counter++;
						}
						else
						{
							break;
						}
					}

				}
			}
			int left_node = it->lnode;
			int right_node = it->rnode;
			std::string ID = createMatchID(left_node, right_node);
			if((it->value > r) && (leftNodes.find(left_node ) == leftNodes.end() && rightNodes.find(right_node) == rightNodes.end()))
			{
				Match m; m.lnode = it->lnode; m.rnode = it->rnode;m.value = 1;
				matches.insert(m);
				leftNodes.insert(it->lnode);
				rightNodes.insert(it->rnode);
				if(seedcheck.find(ID) == seedcheck.end())
				{
					seedcheck.insert(ID);
					counter++;
					for(int i=0; i < _nEdges[ left_node ]; i++)
					{
						for(int j = 0; j < g._nEdges[right_node];j++)
						{
							if(leftNodes.find(_edges[ left_node ][i]) == leftNodes.end() && rightNodes.find(g._edges[ right_node ][j]) == rightNodes.end())
							{
								std::string ID = createMatchID(_edges[ left_node ][i], g._edges[ right_node ][j]);
								if(score_map.find(ID) == score_map.end())
								{
									score_map[ID] = 1;
									if(score_flag)
									{
										Match m;m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = 1;
										scores.insert(m);
									}
								}
								else
								{
									int val = score_map[ID];
									Match m;m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = val;
									std::set<Match, CompareMatches>::iterator it = scores.find(m);
									if(it != scores.end())
										scores.erase(it);
									val+=1;
									score_map[ID] = val + 1;
									m.lnode = _edges[ left_node ][i];m.rnode = g._edges[ right_node ][j];m.value = val;
									scores.insert(m);
								}
							}
						}
					}
				}
			}
			if(it != scores.end())
				scores.erase(it);

////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////
// this part is for garbages collerctor. Numbers are chosen based on my memory.
////////////////////////////////////////////////////////////////

			if((((score_map.size() > 650000000 ||  scores.size() > 100000000) && (matches.size() % 10000 == 0)) || (matches.size() == 500 || matches.size() == 5000 || matches.size() == 50000)) && matchSize != matches.size())
				{
					cout << "erase!" << endl;
					int correct = 0, wrong = 0;
					matchSize = matches.size();
					for (std::set<Match, CompareMatches>::iterator it = matches.begin(); it != matches.end(); ++it )
					{
						if(_inttonodeID[it->lnode] == g._inttonodeID[it->rnode])
						{
							correct++;
						}
						else
						{
							wrong++;
						}
					}
					cout << "Correct: " << correct << " Wrong: " << wrong << endl;

				
					cout << "size map: " <<  score_map.size() << endl;
					int a,b;
					for (std::map< std::string, int>::iterator itt = score_map.begin(); itt != score_map.end(); ++itt )
					{
						untokenizeMatchID( itt->first, a, b );
						if(leftNodes.find(a) != leftNodes.end() || rightNodes.find(b) != rightNodes.end())
						{
							score_map.erase(itt);
						}
					}
					cout << "size map: " <<  score_map.size() << endl;
					cout << "size: " <<  scores.size() << endl;
					for (std::set<Match, CompareMatches>::iterator itt = scores.begin(); itt != scores.end(); ++itt )
					{
						if(leftNodes.find(itt->lnode) != leftNodes.end() || rightNodes.find(itt->rnode) != rightNodes.end())
							{
							scores.erase(itt);
							}
					}
					cout << "size: " <<  scores.size() << endl;
			   	}

			if((matches.size() % 10000 == 0 || matches.size() == 1) && matches.size() != 0 && matches.size() != matchSize )
			{
				matchSize = matches.size();
				if(matches.size() >= 50000)
				{
					tie_break = false;
				}
				bool flag_grbage = true;
				if(flag_grbage && matches.size() % 100 == 0)
				{
					int correct = 0, wrong = 0;
					for (std::set<Match, CompareMatches>::iterator it = matches.begin(); it != matches.end(); ++it )
					{
						if(_inttonodeID[it->lnode] == g._inttonodeID[it->rnode])
						{
							correct++;
						}
						else
						{
							wrong++;
						}
					}
					cout << "Correct: " << correct << " Wrong: " << wrong << endl;
				}

			}
		}
////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////
// Expand the seed set
		int seedCnt = 0;
		if(stopFlag && score_flag)
		{
			cout << "++++++" << endl;
			
			push++;
			for (std::set<Match, CompareMatches>::iterator it = matches.begin(); it != matches.end(); ++it )
			{	
				int left_node = it->lnode;
				int right_node = it->rnode;
				for(int i=0; i < _nEdges[ left_node ]; i++)
				{
					for(int j = 0; j < g._nEdges[right_node];j++)
					{
						if(leftNodes.find(_edges[ left_node ][i]) == leftNodes.end() && rightNodes.find(g._edges[ right_node ][j]) == rightNodes.end())
						{
							std::string ID = createMatchID(_edges[ left_node ][i], g._edges[ right_node ][j]);
							Match m; m.lnode = _edges[ left_node ][i]; m.rnode = g._edges[ right_node ][j];m.value = 1;
							if(seedcheck.find(ID) == seedcheck.end() && seedCnt < push_size)
							{
								seed.push_back(m);
								stopFlag = false;
								seedCnt++;
							}
						}

					}
				}
			}
			
			cout << "Extended seed size: " << seed.size() << endl;
			if(push == push_level - 1 || seed.size() == 0)
			{

				score_flag = false;
				cout << "size: " <<  scores.size() << endl;
				for (std::set<Match, CompareMatches>::iterator itt = scores.begin(); itt != scores.end(); ++itt )
				{
					if(itt->value == 1)
					{
						scores.erase(itt);
					}
				}
				cout << "size: " <<  scores.size() << endl;
				scores.clear();
				cout << "Finish" << endl;
			}
		}
	}

	score_map.clear();
	scores.clear();
	seed.clear();
	leftNodes.clear();
	rightNodes.clear();
	return matches;
}

bool bern(double s){

    random_device rd{}; // use to seed the rng
    mt19937 rng{rd()}; // rng

    bernoulli_distribution d(s);
    return d(rng);
}

void sampleEdgeList ( string inputfilename, string outputfilename, double s)
{
	ifstream infile;
	infile.open(inputfilename.c_str());
	ofstream outfile;
	outfile.open(outputfilename.c_str());
    int n,u,v;
    infile >> n;
    outfile << n << endl;
    while(infile >> u >> v){
        bool flag = bern(s);
        if(flag == 1){
            outfile << u << ' ' << v<< endl;
        }
    }
}
/*
Find the first element with -1 or return -1 if there isn't any
*/
int getUnassignedNode(vector<int> vec){
    for(int i = 0; i < vec.size() ; i++)
        if(vec[i]==-1)
            return(i);
    return(-1);
}

int getMode(vector<int> vec){
    sort(vec.begin(),vec.end());
    int curr_freq = 0 ;
    int max_freq = 0 ;
    int most_frequent_value = vec.front() ;
    int last_seen_value = vec.front() ;

    for( int value : vec )
    {
        if( value == last_seen_value ) ++curr_freq ;
        else
        {
            if( curr_freq > max_freq )
            {
                max_freq = curr_freq ;
                most_frequent_value = last_seen_value ;
            }

            last_seen_value = value ;
            curr_freq = 1 ;
        }
    }
    return(most_frequent_value);
}

double l2_norm(vector<double> const& u){
    double accum = 0.;
    for (int i = 0; i < u.size(); ++i) {
        accum += u[i] * u[i];
    }
    return sqrt(accum);
}

vector<int> Graph::getGiantComponent ( void ){

        int n = getNNodes(); 
        int counter =-1;
        vector<int> membership(getNNodes());
        stack<int>  mystack;
        //Fill membership with -1
        fill (membership.begin(),membership.end(),-1);
        //Next we do a while with elements in membership
        //we need to keep going as long as there are elements with -1 membership
        while(getUnassignedNode(membership) > -1){
            counter++;
            int k = getUnassignedNode(membership);
            mystack.push(k);
            while(!mystack.empty()){
                int k = mystack.top();
                mystack.pop();
                membership[k] = counter;
                int* neighbors = getNeighbors(k);
                //Add neighbors that have -1 in their membership to stack
                for (int j=0; j< getNNeighbors(k);j++ ){
                    if(membership[neighbors[j]] == -1)
                        mystack.push(neighbors[j]);
                }
            }
        }
        //So we can obtain the giant component as 
        int gc_index = getMode(membership);
        //And we fill a vector with the indices of nodes with that membership
        vector<int> giant_comp;
        for(int j = 0; j< membership.size(); j++){
            if(membership[j]==gc_index)
                giant_comp.push_back(j);
        }
        //Now we can get the giant component from the membership
    return(giant_comp);
}

void inducedSubgraph(string inputfilename, vector<int> nodes){
    int u, v, n;
    ifstream file;

        file.open( inputfilename.c_str() );
        file >> n; //Read the number of nodes
        file.close();

    //Now we construct the replacements table which will be O(1)
    vector<int> replacements(n);
    fill (replacements.begin(),replacements.end(),-1);
    int j = 0; 
    int new_val = 0;

    for(int i =0; i < n; i++){
        if(i == nodes[j]){
            j++;
            replacements[i] = new_val;
            new_val++;
        }
    }
    //We rewrite a new file called temp.txt with the relabeling
    ifstream infile;
    infile.open(inputfilename.c_str());
    ofstream outfile;

    string outputfilename = "temp0x0.txt";
    outfile.open(outputfilename.c_str());

    infile >> n; //this isn't used, or rather we already had n
    outfile << nodes.size() << endl;
    while(infile >> u >> v){
        if((replacements[u] != -1) && (replacements[v] != -1)){
            outfile << replacements[u] << ' ' << replacements[v] << endl;
        }
    }
    infile.close();
    outfile.close();
    //And now we delete the original file and rename the second file
    remove(inputfilename.c_str( ));
    rename(outputfilename.c_str(),inputfilename.c_str());
}

/*
Reads graph file and creates two samples by sampling edges with probability s, then intersects the giant components
until we get two correlated graphs on the same nodes that are connected. 
*/
void correlatedGraphs( string inputfilename,double s){
    //Sample the two graphs
    sampleEdgeList(inputfilename,"lgraph.txt",s);
    sampleEdgeList(inputfilename,"rgraph.txt",s);

    //Obtain the giant component, intersect and relabel until the giant component doesn't change size
    string graph_file;
    vector<int> member1;
    vector<int> member2;
    Graph * g;
    do{
    cout<< "Iteration of Connectedness reduction" << endl;
    graph_file = "lgraph.txt";
    g = new Graph( false);
    g->readGraph( graph_file );
    member1 = g->getGiantComponent();

    graph_file = "rgraph.txt";
    g = new Graph( false);
    g->readGraph( graph_file );
    member2 = g->getGiantComponent();

    vector<int> common_comp;
    set_intersection(member1.begin(),member1.end(),member2.begin(),member2.end(),back_inserter(common_comp));

    inducedSubgraph("lgraph.txt", common_comp);
    inducedSubgraph("rgraph.txt", common_comp);
    }while( min(member1.size(),member2.size()) < g->getNNodes());
}
