#include <algorithm>
#include <ctime>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
#include <stack>
#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <sstream>
#include <string>
#include <stdlib.h>
#include <math.h>
#include <vector>
#include "graph.h"
#include <SymEigsSolver.h>
#include <MatOp/SparseSymMatProd.h>
#include <stdio.h> 

using namespace Eigen;
using namespace std;
using namespace Spectra;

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

vector<int> Graph::getGiantComponent ( void ){
    int n = getNNodes();
    int counter = -1;
    vector<int> membership(getNNodes());
    stack<int> mystack;
    int* neighbors;
    
    //Fill membership with -1
    fill (membership.begin(),membership.end(),-1);
    
    //Next we do a while with elements in membership
    //we need to keep going as long as there are elements with -1 membership
    int k = getUnassignedNode(membership);
    while(k > -1){
        k = getUnassignedNode(membership);
        counter++;
        mystack.push(k);
        // Perform a DFS to find all nodes in this component
        while(!mystack.empty()){
            k = mystack.top();
            mystack.pop();
            membership[k] = counter;
            neighbors = getNeighbors(k);
            //Add neighbors that have -1 in their membership to stack
            for (int j=0; j < getNNeighbors(k); j++ ) {
                if( membership[neighbors[j]] == -1 )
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

void inducedSubgraphPACO(string inputfilename, vector<int> nodes){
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

    for(int i = 0; i < n; i++){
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

// New way to do it
void inducedSubgraph(string inputfilename, vector<int> nodes) {
    int u, v, n;
    
    // Open input file and read original number of nodes
    ifstream infile;
    infile.open(inputfilename.c_str());
    infile >> n;
    ofstream outfile;
    
    // Open output file and write new number of nodes
    string outputfilename = "temp0x0.txt";
    outfile.open(outputfilename.c_str());
    outfile << nodes.size() << endl;
    
    // For keeping track of remapped node values, default -1
    vector<int> replacements(n);
    fill(replacements.begin(), replacements.end(), -1);
    
    int nodeCount = 0;
    
    while( infile >> u >> v ) {
        if( replacements[u] == -1 ) {
            replacements[u] = nodeCount++;
        }
        if( replacements[v] == -1 ) {
            replacements[v] = nodeCount++;
        }
        outfile << replacements[u] << ' ' << replacements[v] << endl;
    }
    infile.close();
    outfile.close();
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
        delete g;

        graph_file = "rgraph.txt";
        g = new Graph( false);
        g->readGraph( graph_file );
        member2 = g->getGiantComponent();

        vector<int> common_comp;
    set_intersection(member1.begin(),member1.end(),member2.begin(),member2.end(),back_inserter(common_comp));

        inducedSubgraph("lgraph.txt", common_comp);
        inducedSubgraph("rgraph.txt", common_comp);
    } while( member1.size() != member2.size() );
}
