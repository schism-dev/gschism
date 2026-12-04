#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <metis.h>
#include <cassert>  

#include "../include/misc.h"
#include "../include/grid_helper_types.h"

namespace py = pybind11;  

constexpr int internalNode = -1;
constexpr int landNode = -2;

// 

// elnode(4, nElements) -> Global index to the nodes that form the element
// elside(4, nElements) -> Global index to the sides of the element
// i34[nElements] -> Number of nodes per element
// ic3[4, nElements] -> For each element, global index to the other element that shares the side 
// isdel[2, nSides] -> Global index to the elements that share the side
// isidenodes[2, nSides] -> Global index to the nodes that form the side
// nodeNeighElems[:, nNodes]: ArrayOfRows -> Global index to the nodes that are neighbors of each node
// nodeNeighNodes[:, nNodes]: ArrayOfRows -> Global index to the nodes that are neighbors of each node



void buildListsOfElementNeighbors(const Array2D<int>& elnode, const std::vector<int>& i34, 
                             const std::vector<int>& isbnd, int nElements, int nNodes, 
                             ArrayOfRows<int>& nodeNeighElems, ArrayOfRows<int>& nodeNeighNodes) {

    std::vector<size_t> nne(nNodes, 0);  // Node neighbor element counts.

    // Count elements connected to each vertex
    for (int i = 0; i < nElements; i++) {
        int nVerts = i34[i];
        
        // Add one to connection count for each vertex in this element
        for (int j = 0; j < nVerts; j++) {
            int vertex = elnode(j, i);   
            nne[vertex]++;
        }
    }

    // Check for hanging nodes
    int nHanging = 0;
    for (int ip = 0; ip < nNodes; ip++) {
        if (nne[ip] == 0) {
            printFormatted("Hanging node found: %d", ip + 1);
            nHanging++;
        }
    }

    if (nHanging > 0) {
        char msg[256];
        snprintf(msg, sizeof(msg), "%d hanging nodes found", nHanging);
        throw std::runtime_error(msg);
    }

    // Create the node-to-elements mapping array
    nodeNeighElems.rebuild(nne);

    // Build node-to-elements mapping
    std::fill(nne.begin(), nne.end(), 0);  // Reset connection counts
    for (int elemIdx = 0; elemIdx < nElements; elemIdx++) {
        progressBar("Building node-to-element mapping", elemIdx, nElements, ansi::YELLOW, 20);
        int nVerts = i34[elemIdx];

        // For each vertex in this element
        for (int i = 0; i < nVerts; i++) {
            int vertex = elnode(i, elemIdx);   

            // Add element to vertex's connection list
            const int j = nne[vertex]; //j: 0-based

            // Add element to vertex's connection list
            nodeNeighElems(vertex, j) = elemIdx;

            nne[vertex]++;
        }
    }

    print("");

} //buildListsOfElementNeighbors


void buildListsOfNodeNeighbors(const Array2D<int>& elnode, const std::vector<int>& i34, 
                              const std::vector<int>& isbnd, int nElements, int nNodes, 
                              ArrayOfRows<int>& nodeNeighElems, ArrayOfRows<int>& nodeNeighNodes) {

    // Build node-to-nodes mapping.
    // NOTE: A node is considered a neighborg of another if there is an element that contains both. 
    // They don't need to be connected.

    std::vector<size_t> nnp(nNodes, 0);  // Node neighbor node counts.

    // First pass: count number of neighboring nodes
    for (int i = 0; i < nNodes; i++) {
        // For each element containing this node
        for (size_t j = 0; j < nodeNeighElems.rowSize(i); j++) {
            const int ie = nodeNeighElems(i, j);
            
            if (j == nodeNeighElems.rowSize(i) - 1) {  // Last element
                if (isbnd[i] == internalNode) {  // Internal node
                    nnp[i] += i34[ie] - 2;  // Exclude self and duplicate
                } else {  // Boundary node
                    nnp[i] += i34[ie] - 1;  // Only exclude self
                }
            } else {  // Not last element
                nnp[i] += i34[ie] - 2;  // Exclude self and duplicate
            }
        }
    }

    // Allocate space
    nodeNeighNodes.rebuild(nnp);

    // Second pass: fill the neighbors array
    std::vector<size_t> currentCount(nNodes, 0);

    for (int i = 0; i < nNodes; i++) {
        // For each element containing this node

        progressBar("Building node-to-node mapping", i, nNodes, ansi::YELLOW, 20);

        for (size_t j = 0; j < nodeNeighElems.rowSize(i); j++) {
            const int ie = nodeNeighElems(i, j);

                        
            // Find position of node i in this element
            int ii = -1;
            for (int k = 0; k < i34[ie]; k++) {
                if (elnode(k, ie) == i) {
                    ii = k;
                    break;
                }
            }
            if (ii == -1) {
                throw std::runtime_error("Node " + std::to_string(i) + " not found in element " + std::to_string(ie));
            }
            


            // Add nodes counter-clockwise around this node
            for (int k = 1; k < i34[ie] - 1; k++) {
                nodeNeighNodes(i, currentCount[i]) = elnode(nxq(k, ii, i34[ie]), ie);
                currentCount[i]++;
            }
            
            // For the last element in the ball around node i
            if (j == nodeNeighElems.rowSize(i) - 1) {  // Last element
                int lastNode = elnode(nxq(i34[ie] - 1, ii, i34[ie]), ie);
  
                
                if (isbnd[i] == internalNode) {  // Internal node 
                    // Check if the ball is complete - last node should match first node
                    if (lastNode != nodeNeighNodes(i, 0)) {
                        throw std::runtime_error("Broken ball for node " + std::to_string(i) + 
                            ": last node " + std::to_string(lastNode) + 
                            " doesn't match first node " + std::to_string(nodeNeighNodes(i, 0)));
                    }
                } else {  // Boundary node
                    // For boundary nodes, add the last node
                    nodeNeighNodes(i, currentCount[i]) = lastNode;
                    currentCount[i]++; //this makes currentCount incorrect but it's discarded
                }
            }
        } //for jth elem

    } //for node i

    print("");
    
} //buildListsOfNodeNeighbors


AdjacencyList buildAdjacencyList(const Array2D<int>& elnode, const std::vector<int>& i34, 
                                 const ArrayOfRows<int>& nodeNeighElems, int nElements) {
    // First pass: count edges
    int ntedge = 0;  // total number of edges
    int mxnedge = 0;  // max number of local edges
    std::vector<int> tempAdjncy(1000, 0);  // temporary array for single element

    for (int ie = 0; ie < nElements; ie++) {
        progressBar("Building adjacency list", ie, nElements, ansi::MAGENTA, 20);
        int nedge = 0;  // number of local edges
        std::fill(tempAdjncy.begin(), tempAdjncy.end(), 0);  // reset array

        // For each node in element
        for (int j = 0; j < i34[ie]; j++) {
            int ip = elnode(j, ie);

            // For each element connected to this node
            for (size_t k = 0; k < nodeNeighElems.rowSize(ip); k++) {

                const int je = nodeNeighElems(ip, k);

                // Check if je is not ie and not already in tempAdjncy
                if (je != ie) {
                    bool found = false;
                    for (int m = 0; m < nedge; m++) {
                        if (tempAdjncy[m] == je) {
                            found = true;
                            break;
                        }
                    }
                    
                    if (!found) {
                        if (nedge >= 1000) {
                            throw std::runtime_error("Number of edges exceeds temporary array size (1000)");
                        }
                        tempAdjncy[nedge] = je;
                        nedge++;
                    }
                }
            }
        }
        ntedge += nedge;
        mxnedge = std::max(mxnedge, nedge);
    }
    print("");

    // Allocate arrays for graph
    AdjacencyList result;
    result.xadj.resize(nElements + 1, 0);
    result.adjncy.resize(ntedge, 0);
    result.adjwgt.resize(ntedge, 0);
    result.ntedge = ntedge;

    // Second pass: build edge list and weights
    result.xadj[0] = 0; 

    for (int ie = 0; ie < nElements; ie++) {
        progressBar("Second pass: edge list and weights", ie, nElements, ansi::MAGENTA, 20);
        int nedge = 0;

        for (int j = 0; j < i34[ie]; j++) {
            int ip = elnode(j, ie);

            for (size_t k = 0; k < nodeNeighElems.rowSize(ip); k++) {

                const int je = nodeNeighElems(ip, k);

                if (je != ie) {
                    // Check if je is not already in adjncy
                    bool found = false;
                    for (int l = result.xadj[ie]; l < result.xadj[ie] + nedge; l++) {
                        if (result.adjncy[l] == je) {
		            //new31: missing # of levels (nlev) Weighting for domain decomposition
                            result.adjwgt[l] = (2 * i34[je] - 3);
                            found = true;
                            break;
                        }
                    } //for l

                    if (!found) {
                        result.adjncy[result.xadj[ie] + nedge] = je;
                        result.adjwgt[result.xadj[ie] + nedge] = (2 * i34[je] - 1); //new31
                        nedge++;
                    }
                } //if je
            } //for k
        }
        result.xadj[ie + 1] = result.xadj[ie] + nedge;
    } //for ie
    print("");

    return result;
} //buildAdjacencyList


void buildElementSideElementTable(const Array2D<int>& elnode, const std::vector<int>& i34,
                                  const ArrayOfRows<int>& nodeNeighElems, 
                                  int nElements, int nNodes, 
                                  Array2D<int>& elside, Array2D<int>& isdel, 
                                  Array2D<int>& ic3, Array2D<int>& isidenode,
                                  int &nSides) {

    // Builds the table (ic3) that maps each side of an element to the element that shares the side


    for (int ie = 0; ie < nElements; ie++) {
        progressBar("Building element-side-element table", ie, nElements, ansi::CYAN, 20);
        for (int k = 0; k < i34[ie]; k++) {
            ic3(k, ie) = -1;
            // Get nodes for this side
            const int loc_n1 = nxq(1, k, i34[ie]);
            const int loc_n2 = nxq(2, k, i34[ie]); 

            const int n1 = elnode(loc_n1, ie);
            const int n2 = elnode(loc_n2, ie);

            // Look for matching element
            for (size_t l = 0; l < nodeNeighElems.rowSize(n1); l++) {

                const int je = nodeNeighElems(n1, l);

                // Check if this element shares n2
                if (je != ie) {
                    // Check if n2 exists in element je
                    bool found = false;
                    for (int m = 0; m < i34[je]; m++) {
                        if (elnode(m, je) == n2) {
                            found = true;
                            break;
                        }
                    }
                    
                    if (found) {
                        ic3(k, ie) = je;
                        break;
                    }
                }
            } //for l

            // Check orientation
            int je = ic3(k, ie);
            if (je != -1) {
                for (int l = 0; l < i34[je]; l++) {
                    int n1_je = nxq(0, l, i34[je]);
                    int n2_je = nxq(1, l, i34[je]);

                    if (elnode(n1_je, je) == n1 && elnode(n2_je, je) == n2) {
                        throw std::runtime_error("Elem " + std::to_string(ie+1) + 
                                              " and " + std::to_string(je+1) + 
                                              " have opposite orientation");
                    }
                }
            }
        } //for k
    } //for ie
    print("");

    // Count global number of sides and build global element-side index table
    int ns = 0;

    printFormatted(ansi::blue("Building global element-side index table"));
    for (int ie = 0; ie < nElements; ie++) {
        for (int j = 0; j < i34[ie]; j++) {  // Visit each side associated with element ie

            // if the side is not a boundary side.
            if (ic3(j, ie) != -1) {
                if (ie < ic3(j, ie)) { 
                // To avoid double counting sides, we only count each side once.

                    elside(j, ie) = ns;

                    const int je = ic3(j, ie);
		    //new31: following check is not needed, as it's same as the check 7 lines above
                    if (je != -1) {  
                        
                        int l = -1;
                        
                        // Find matching side in neighboring element
                        for (int k = 0; k < i34[je]; k++) {
                            if (ic3(k, je) == ie) {
                                l = k;
                                break;
                            }
                        }
                        
                        if (l == -1) {
                            throw std::runtime_error("AQUIRE_HGRID: Wrong ball info for elements " + 
                                                std::to_string(ie) + ", " + 
                                                std::to_string(j) + ", " + 
                                                std::to_string(ns));
                        }
                        elside(l, je) = ns;
                        // isdel(1, ns) = je;
                    }
                    ns++;
                } //if (ie < ic3(j, ie))
  
            } //if internal side
            else //bnd side
            {
                elside(j, ie) = ns;
                ns++;
            }
        }
    }

    if (ns < nElements || ns < nNodes) {
        throw std::runtime_error("AQUIRE_HGRID: weird grid with ns < ne or ns < np: " + 
                               std::to_string(nNodes) + ", " + 
                               std::to_string(nElements) + ", " + 
                               std::to_string(ns));
    }


    // Build isdel
    nSides = ns;

    isdel.resize(2, nSides); 
    isidenode.resize(2, nSides);
    for (int ie = 0; ie < nElements; ie++) {
        
        for (int j = 0; j < i34[ie]; j++) {
            const int jsj = elside(j, ie);  

            if (jsj==-1) {
                throw std::runtime_error("jsj==-1");
            }

            const int n1 = elnode(nxq(1, j, i34[ie]), ie);
            const int n2 = elnode(nxq(2, j, i34[ie]), ie);

            //new31: The following should be fatal/assert? [FIXED]
            if (n1==-1) {
                throw std::runtime_error("n1==-1");
            }
            if (n2==-1) {
                throw std::runtime_error("n2==-1");
            }   


            if (ic3(j,ie) == -1 || (ic3(j,ie) > -1 && ie < ic3(j,ie)))
            {
                isdel(0,jsj)=ie;
                isdel(1,jsj)=ic3(j,ie);
                isidenode(0,jsj)=n1;
                isidenode(1,jsj)=n2;
            }
            else
            {
                isdel(0,jsj)=ic3(j,ie);
                isdel(1,jsj)=ie;
                isidenode(0,jsj)=n2;
                isidenode(1,jsj)=n1;
            }
        } // for j=1:i34
    } //for ie


    print("");

} // build side info


// void buildSideData(int nElements, int nSides, 
//                   const Array2D<int>& elnode, const Array2D<int>& elside, const std::vector<int>& i34,
//                   const Array2D<int>& ic3, const ArrayOfRows<int>& nodeNeighElems,
//                   const Array2D<int>& isdel, const Array2D<int>& isidenode,
//                   const Array2D<double>& xcj, const Array2D<double>& ycj, const Array2D<double>& zcj,
//                   const Array2D<double>& dps, const Array2D<double>& side) {
    
//     for (int ie = 0; ie < nElements; ie++) {
        
//         for (int j = 0; j < i34[ie]; j++) {
//             int jsj = elside(j, ie);  // Side index
//             int n1 = elnode(nxq(0, j, i34[ie]), ie);  // First node of side
//             int n2 = elnode(nxq(1, j, i34[ie]), ie);  // Second node of side
            
//             // Check if this is a new local side
//             if (ic3(j, ie) == 0 || 
//                (ic3(j, ie) > 0 && iegb < ielg(std::max(0, ic3(j, ie)))) ||
//                (ic3(j, ie) < 0 && iegb < std::abs(ic3(j, ie)))) {
                
//                 // Store element indices and nodes in original orientation
//                 isdel[0, jsj] = ie;
//                 isdel[1, jsj] = ic3(j, ie);
//                 isidenode[0, jsj] = n1;
//                 isidenode[1, jsj] = n2;
//             } else {
//                 // Old augmented subdomain boundary side (reverse orientation)
//                 isdel[0, jsj] = ic3(j, ie);
//                 isdel[1, jsj] = ie;
//                 isidenode[0, jsj] = n2;  // Note reversed order
//                 isidenode[1, jsj] = n1;
//             }
            
//             // Calculate side center coordinates
//             xcj[jsj] = (xnd[n1] + xnd[n2]) * 0.5;
//             ycj[jsj] = (ynd[n1] + ynd[n2]) * 0.5;
//             if (ics == 2) {  // 3D case 
//                 zcj[jsj] = (znd[n1] + znd[n2]) * 0.5;
//             }
            
//             // Calculate depth and length
//             dps[jsj] = (dp[n1] + dp[n2]) * 0.5;
            
//             // Calculate side length
//             double dx = xnd[n2] - xnd[n1];
//             double dy = ynd[n2] - ynd[n1];
//             double dz = (ics == 2) ? znd[n2] - znd[n1] : 0.0;
//             side[jsj].length = std::sqrt(dx*dx + dy*dy + dz*dz);
            
//             if (side[jsj].length == 0.0) {
//                 throw std::runtime_error("Zero length side: " + std::to_string(jsj));
//             }
//         }
//     }
// }


void reorderElementsCounterClockwise(int np, const std::vector<int>& isbnd, 
                                     ArrayOfRows<int>& nodeNeighElems,
                                     const Array2D<int>& elnode, const std::vector<int>& i34,
                                     const Array2D<int>& ic3) {
    for (int i = 0; i < np; i++) {
        progressBar("Reordering node elements counter-clockwise", i, np, ansi::LIGHT_BLUE, 20);
        // If it is a boundary node, starts with a boundary element

        if (isbnd[i] != internalNode) {
            // Find first boundary element and place it first
            int icount = 0;
            for (size_t ielocal = 0; ielocal < nodeNeighElems.rowSize(i); ielocal++) {
                const int ie = nodeNeighElems(i, ielocal);

                // Find local index of current node i in element ie
                int ilocal = -1;
                for (int l = 0; l < i34[ie]; l++) {
                    if (elnode(l, ie) == i) {
                        ilocal = l;
                        break;     
                    }
                }
                if (ilocal == -1) {
                    throw std::runtime_error("Node " + std::to_string(i+1) + 
                                             " not found in its own element " + 
                                             std::to_string(ie+1));
                }

                // If ilocal is a boundary node and ilocal-1 is too, then this is a boundary element
                if (ic3(nxq(-1, ilocal, i34[ie]), ie) == -1) {
                    icount++;
                    nodeNeighElems(i, 0) = ie;
                }
            } //for ielocal   

            if (icount != 1) {   
                printStackTrace();  
                throw std::runtime_error("Illegal boundary node " + std::to_string(i+1) + 
                                         ": found " + std::to_string(icount) + 
                                         " boundary elements");
            }
        } //if bnd node     

        // For all nodes: recompute remaining elements in counter-clockwise order
	// Bnd node: use original 1st elem 
        for (size_t j = 1; j < nodeNeighElems.rowSize(i); j++) {
            // Get previous element
            const int ie = nodeNeighElems(i, j - 1);
            // Find local index of node i in element ie
            int ilocal = -1;
            for (int l = 0; l < i34[ie]; l++) {
                if (elnode(l, ie) == i) {
                    ilocal = l;
                    break;
                }
            }
            if (ilocal == -1) {
                throw std::runtime_error("Node " + std::to_string(i+1) + 
                                         " not found in its own element " + 
                                         std::to_string(ie+1));
            }

            // Find next element by going two sides back counter-clockwise
            const int newElement = ic3(nxq(-2, ilocal, i34[ie]), ie);

            if (newElement == -1) {
                throw std::runtime_error("Incomplete ball around node " + 
                                         std::to_string(i+1) + 
                                         " at surrounding local element " + 
                                         std::to_string(j));
            }

            nodeNeighElems(i, j) = newElement;
        }

  
    }
    print("");
} //reorderElementsCounterClockwise

void reorderPartitionNodes(
    const std::vector<idx_t>& partitions,
    const AdjacencyList& fullAdjList,
    int targetPartition) 
{

        // Set up METIS options specifically for node reordering
    idx_t options[METIS_NOPTIONS];
    METIS_SetDefaultOptions(options);
    
    // Optimize for fill reduction
    options[METIS_OPTION_NSEPS] = 1;      // Number of separators: fewer separators = faster
    options[METIS_OPTION_NITER] = 5;      // Number of refinement iterations
    options[METIS_OPTION_UFACTOR] = 1;    // Ultra-tight balance for better locality
    options[METIS_OPTION_COMPRESS] = 1;   // Compress graph for faster processing
    options[METIS_OPTION_CCORDER] = 1;    // Connected components ordered separately

    // Count nodes in this partition
    int nNodesInPartition = std::count(partitions.begin(), partitions.end(), targetPartition);
    
    // Create mapping of old to new indices
    std::vector<int> localToGlobal;
    localToGlobal.reserve(nNodesInPartition);
    
    // Create reverse mapping (global to local)
    std::vector<int> globalToLocal(partitions.size(), -1);
    int localIdx = 0;
    for (size_t i = 0; i < partitions.size(); i++) {
        if (partitions[i] == targetPartition) {
            localToGlobal.push_back(i);
            globalToLocal[i] = localIdx++;
        }
    }

    // Build local adjacency list
    std::vector<idx_t> xadj;
    std::vector<idx_t> adjncy;
    
    xadj.push_back(0);
    for (const auto& globalIdx : localToGlobal) {
        // For each node in partition
        for (int j = fullAdjList.xadj[globalIdx]; j < fullAdjList.xadj[globalIdx + 1]; j++) {
            int neighbor = fullAdjList.adjncy[j];
            // Only include edges to nodes in same partition
            if (partitions[neighbor] == targetPartition) {
                adjncy.push_back(globalToLocal[neighbor]);
            }
        }
        xadj.push_back(adjncy.size());
    }

    // Prepare arrays for METIS
    std::vector<idx_t> perm(nNodesInPartition);    // Will hold new ordering
    std::vector<idx_t> iperm(nNodesInPartition);   // Inverse permutation

#ifdef popo
    // Call METIS
    printFormatted(ansi::yellow("Reordering partition %d with %d nodes"), targetPartition, nNodesInPartition);
    int ret = METIS_NodeND(
        &nNodesInPartition,  // number of vertices
        xadj.data(),         // adjacency structure
        adjncy.data(),       // adjacency structure
        nullptr,             // weights of vertices
        options,             // options
        &perm[0],            // permutation array
        &iperm[0]            // inverse permutation array
    );

    if (ret != METIS_OK) {
        throw std::runtime_error("METIS_NodeND failed");
    }

    for (int i = 0; i < 100; i++) {
        printFormatted(ansi::green("perm[%d] = %d, iperm[%d] = %d"), i, perm[i], i, iperm[i]);
    }
#endif
    // perm now contains the new ordering
    // perm[old_local_idx] = new_local_idx
    // iperm[new_local_idx] = old_local_idx
}

void partitionNodesAndSides(int nElements, int nNodes, int nSides,
                            const Array2D<int>& elnode, const std::vector<int>& i34, 
                            const Array2D<int>& ic3, const Array2D<int>& isdel,
                            const std::vector<idx_t>& partitions,
                            const ArrayOfRows<int>& nodeNeighElems,
                            std::vector<int> &partNodes, std::vector<int> &partSides)
{
    // Assigns nodes and sides also to different partitions. This is done by choosing
    // the partition of one of the elements that the node belongs to.

    partNodes.resize(nNodes);
    partSides.resize(nSides);


    // Assign nodes to partitions
    for (int in = 0; in < nNodes; in++) {
        const int numElementsPerNode = nodeNeighElems.rowSize(in);

        // Choses one of the elements that the node belongs to and assigns the partition
        // of that element to the node.
        const int le = rand() % numElementsPerNode; // % remainder so a random # in [0,numElementsPerNode-1] 

        const int ie = nodeNeighElems(in, le);
        partNodes[in] = partitions[ie];
    }

    printFormatted(ansi::blue("Partitioning sides = %d"), nSides);

    // Assign sides to partitions
    for (int is = 0; is < nSides; is++) {

        int le = rand() % 2;
        if (isdel(le, is) == -1) le = 1 - le;
        partSides[is] = partitions[isdel(le, is)];
    }

}


// Helper functions to convert C++ arrays to Python arrays
template<typename T>
py::array_t<T> toPyArray(const std::vector<T>& data) {
    auto array = py::array_t<T>(data.size());
    //Assign to a ptr of type T (i.e., T*)
    auto ptr = static_cast<T*>(array.request().ptr);
    std::copy(data.begin(), data.end(), ptr);
    return array;
}

template<typename T>
py::array_t<T> toPyArray(const Array2D<T>& data) {
    // Keep a true 2D shape even when a dimension is 0 (e.g. nope==0 -> iond (0,0)).
    // A default-constructed py::array_t is 1D/empty and breaks `rows, cols = arr.shape`.
    const py::ssize_t rows = static_cast<py::ssize_t>(data.rows());
    const py::ssize_t cols = static_cast<py::ssize_t>(data.cols());
    auto array = py::array_t<T>({rows, cols});
    if (rows == 0 || cols == 0) return array;

    auto ptr = static_cast<T*>(array.request().ptr);
    if (ptr == nullptr) {
        throw std::runtime_error("Failed to allocate memory for Python array");
    }
    std::copy(&data(0,0), &data(0,0) + data.rows() * data.cols(), ptr);
    return array;
}

template<typename T>
py::tuple toPyArray(const ArrayOfRows<T>& data) {
    if (data.rows() == 0 || data.nonzeroCount() == 0) {
        return py::array_t<T>();  // Return empty array
    }

    auto array = py::array_t<T>({static_cast<pybind11::ssize_t>(data.nonzeroCount())});
    auto ptr = static_cast<T*>(array.request().ptr);

    auto arrayIndices = py::array_t<T>({static_cast<pybind11::ssize_t>(data.rows() + 1)});
    auto ptrIndices = static_cast<T*>(arrayIndices.request().ptr);

    if (ptr == nullptr) {
        throw std::runtime_error("Failed to allocate memory for Python array");
    }


    std::copy(data.data_ptr(), data.data_ptr() + data.nonzeroCount(), ptr);
    std::copy(data.rowStarts_ptr(), data.rowStarts_ptr() + data.rows() + 1, ptrIndices);
    return py::make_tuple(array, arrayIndices);
}



int findSideBoundaryType(int n1, int n2,
                         const Array2D<int>& iond, const std::vector<int>& nond, int nope,
                         const Array2D<int>& ilnd, const std::vector<int>& nlnd, int nland,
                         bool& isLand)
{
    isLand = false;

    // Check land segments
    for (int i = 0; i < nland; i++) {
        for (int j = 0; j < nlnd[i] - 1; j++) {
            const int b1 = ilnd(i, j);
            const int b2 = ilnd(i, j + 1);
            if (b1 < 0 || b2 < 0) continue;
            if ((b1 == n1 && b2 == n2) || (b1 == n2 && b2 == n1)) {
                isLand = true;
                return i;   // land segment index
            }
        }
    }

    // Check open segments
    for (int i = 0; i < nope; i++) {
        for (int j = 0; j < nond[i] - 1; j++) {
            const int b1 = iond(i, j);
            const int b2 = iond(i, j + 1);
            if (b1 < 0 || b2 < 0) continue;
            if ((b1 == n1 && b2 == n2) || (b1 == n2 && b2 == n1)) {
                isLand = false;
                return i;   // open segment index
            }
        }
    }

    return -1;  // not a boundary segment edge
} //findSideBoundaryType


void countPartitionSizes(
    int nPartitions, int nElements, int nNodes, int nSides,
    const std::vector<idx_t>& partElements,
    const std::vector<int>& partNodes,
    const std::vector<int>& partSides,
    const std::vector<int>& isbnd,
    const Array2D<int>& isidenode,
    const Array2D<int>& iond, const std::vector<int>& nond, int nope,
    const Array2D<int>& ilnd, const std::vector<int>& nlnd, int nland,
    std::vector<int>& numPartElements,
    std::vector<int>& numPartNodes,
    std::vector<int>& numPartSides,
    std::vector<int>& numPartBoundaryNodes,
    std::vector<int>& numPartBoundarySides)
{
    std::fill(numPartElements.begin(), numPartElements.end(), 0);
    std::fill(numPartNodes.begin(), numPartNodes.end(), 0);
    std::fill(numPartSides.begin(), numPartSides.end(), 0);
    std::fill(numPartBoundaryNodes.begin(), numPartBoundaryNodes.end(), 0);
    std::fill(numPartBoundarySides.begin(), numPartBoundarySides.end(), 0);
    for (int ie = 0; ie < nElements; ie++) {
        const int p = static_cast<int>(partElements[ie]);
        numPartElements[p]++;
    }
    for (int in = 0; in < nNodes; in++) {
        const int p = partNodes[in];
        numPartNodes[p]++;
        if (isbnd[in] >= 0)  // open BC only; matches populateNodes
            numPartBoundaryNodes[p]++;
    }
    for (int is = 0; is < nSides; is++) {
        const int p = partSides[is];
        numPartSides[p]++;
        const int n1 = isidenode(0, is);
        const int n2 = isidenode(1, is);
        if (isbnd[n1] == internalNode || isbnd[n2] == internalNode)
            continue;
        bool isLand = false;
        const int isbs = findSideBoundaryType(
            n1, n2, iond, nond, nope, ilnd, nlnd, nland, isLand);
        if (isbs >= 0)
            numPartBoundarySides[p]++;
    }
} //countPartitionSizes

//To Numpy arrays first (CPU)
std::tuple<py::array_t<int32_t>,    // i34
           py::array_t<int32_t>,    // partElements
           py::array_t<int32_t>,    // partNodes
           py::array_t<int32_t>,    // partSides
           py::array_t<int32_t>,    // elnode
           py::array_t<int32_t>,    // elside
           py::array_t<double>,     // nodeCoords
           py::array_t<double>,     // nodeCoords_ll
           py::array_t<int32_t>,    // ic3
           py::array_t<int32_t>,    // isdel
           py::array_t<int32_t>,    // isidenode
           py::array_t<int32_t>,    // isbnd
           py::array_t<int32_t>,    // nond
           py::array_t<int32_t>,    // nlnd
           py::array_t<int32_t>,    // iond
           py::array_t<int32_t>,    // ilnd
           py::tuple,               // nodeNeighElems
           py::tuple,               // nodeNeighNodes
           py::array_t<int32_t>,    // numPartElements
           py::array_t<int32_t>,    // numPartNodes
           py::array_t<int32_t>,    // numPartSides
           py::array_t<int32_t>,    // numPartBoundaryNodes
           py::array_t<int32_t>     // numPartBoundarySides
        >
//idx_t defined in Metis; need to be consistent here
//'&' ref/alias
readHGrid(const std::string& filename, const std::string& filename_ll, idx_t nPartitions, int ncor) {

    
    // Read the header information
    std::ifstream file(filename);
    if (!file.is_open()) throw std::runtime_error("Could not open file");
    
    
    // Read mesh name
    std::string meshName;
    std::getline(file, meshName); //read 1 line

    // Read element and node counts
    int nElements, nNodes, nSides;

    auto numElementsNodes = readInts(file);
    nElements = numElementsNodes[0];
    nNodes    = numElementsNodes[1];

    
    // Initialize arrays for node and element data
    Array2D<double> nodeCoords(3, nNodes);      // [x, y, depth]
    std::vector<int> i34(nElements);    // Number of nodes per element
    Array2D<int> elnode(4, nElements, -1);  // Node indices for each element; init as -1
    Array2D<int> elside(4, nElements, -1);

    printFormatted("%s: %i, %s: %i", ansi::blue("n_nodes: ").c_str(), nNodes, ansi::green("n_elements: ").c_str(), nElements); 

    // Read node information
    std::string line;
    for (int i = 0; i < nNodes; i++) {

        progressBar("Reading nodes", i, nNodes, ansi::BLUE, 20);
        std::getline(file, line);
        std::istringstream nodeIss(line); 
        int index;
        nodeIss >> index; //ID  

        try {
            for (int j = 0; j < 3; j++) {
                nodeIss >> nodeCoords(j, i);
            }
        } catch (const std::exception& e) {
            std::cerr << "Error reading node " << i << std::endl;
            std::cerr << "Line: " << line << std::endl;
            throw;
        }
    }

    // Read element information
    print("");
    for (int i = 0; i < nElements; i++) {
        progressBar("Reading elements", i, nElements, ansi::GREEN, 20);
        std::getline(file, line);
        std::istringstream elemIss(line);
        int index;  // Skip the index
        elemIss >> index;
        try {
            elemIss >> i34[i];  // Number of nodes in element
            for (int j = 0; j < i34[i]; j++) {
                int nodeIndex;
                elemIss >> nodeIndex;
                elnode(j, i) = nodeIndex - 1;  // Convert to 0-based indexing
            }
            
        } catch (const std::exception& e) {
            std::cerr << "Error reading element " << i << std::endl;
            std::cerr << "Line: " << line << std::endl;
            throw;
        }
    }
    print("");

    // Read open boundary information
    // Read number of open boundary segments and total boundary nodes
    int nope = readInt(file);  
    int neta = readInt(file);  

    // First pass: count max nodes per segment and verify total
    int mnond = 0;  // max number of nodes per segment
    int nt = 0;     // total node count
    std::vector<std::vector<int>> segmentNodes;  // temporarily store nodes per segment (2D dynamic container)

    // Process open boundary segments
    for (int k = 0; k < nope; k++) {

        progressBar("Reading open boundaries", k + 1, nope, "\033[33m", 20);

        int nn = readInt(file);  // number of nodes in this segment

        mnond = std::max(mnond, nn);
        nt += nn;
        // Read node indices for this segment
        std::vector<int> segment(nn);
        for (int i = 0; i < nn; i++) {
            segment[i] = readInt(file) - 1;  // Convert to 0-based indexing
        }
        segmentNodes.push_back(segment);
        

    }
    print("");
    
    if (neta != nt) {
        char msg[256];
        snprintf(msg, sizeof(msg), "neta (%d) != total # of open boundary nodes (%d)", neta, nt);
        throw std::runtime_error(msg);
    }

    // Allocate arrays for open boundary segments
    std::vector<int> nond(nope, 0);                    // nodes per segment (init as 0)
    Array2D<int> iond(nope, mnond, -1);                // node indices for each segment
    std::vector<int> isbnd(nNodes, internalNode);      // is open boundary 

    // Fill the arrays using stored segment_nodes
    for (size_t k = 0; k < segmentNodes.size(); k++) {
        const auto& nodes = segmentNodes[k]; //& is ref/alias, so use . below (not ->)
        int nn = nodes.size();
        nond[k] = nn;
        
        // Copy node indices
        for (int i = 0; i < nn; i++) {
            iond(k, i) = nodes[i];
        }

        // Mark boundary nodes (new31: last open bnd wins?) [I THINK THIS IS CORRECT (see explanation in email)]
        for (int ip : nodes) {
            isbnd[ip] = k;
        }

        // Check for looped boundaries
        if (nodes[0] == nodes[nodes.size()-1]) {
            char msg[256];
            snprintf(msg, sizeof(msg), "Looped open boundary: %lud", k+1);
            throw std::runtime_error(msg);
        }
    }

    if (nope > 0) {
        std::string msg = "Read " + std::to_string(nope) + " open boundary segments with " + std::to_string(nt) + " total nodes";
        print(msg);
    }

    // Read land boundary information
    // Read number of land boundary segments and total boundary nodes
    std::getline(file, line); 
    std::istringstream iss1(line); //small diff from readInt
    int nland;
    iss1 >> nland;

    std::getline(file, line); 
    std::istringstream iss2(line);
    int nvel;
    iss2 >> nvel;

    // First pass: count max nodes per segment and verify total
    int mnlnd = 0;  // max number of nodes per segment
    nt = 0;     // total node count reset for land boundaries
    segmentNodes.clear();  // temporarily store nodes per segment

    for (int k = 0; k < nland; k++) {
        progressBar("Reading land boundaries", k, nland, ansi::BLUE, 20);
        // Read number of nodes in this segment
        std::getline(file, line);
        std::istringstream iss(line);
        int nn, islandFlag;
        iss >> nn >> islandFlag;
        mnlnd = std::max(mnlnd, nn);
        nt += nn;

        // Read and store node indices
        std::vector<int> nodes(nn + islandFlag);
        for (int i = 0; i < nn; i++) {
            std::getline(file, line);
            std::istringstream iss(line);
            iss >> nodes[i];
            nodes[i]--;  // Convert to 0-based indexing
        }

	//new31: Close off island bnd here but not below? (not in original code)
        if (islandFlag == 1) {
            nodes[nn] = nodes[0];
        }

        segmentNodes.push_back(nodes);

 
    }

    print("");
    if (nvel != nt) {
        throw std::runtime_error("nvel (" + std::to_string(nvel) + 
                               ") != total # of land boundary nodes (" + 
                               std::to_string(nt) + ")");
    }

    // Allocate arrays for land boundary segments
    std::vector<int> nlnd(nland, 0);      // nodes per segment
    Array2D<int> ilnd(nland, mnlnd, -1);

    // Fill the arrays using stored segment_nodes
    for (size_t k = 0; k < segmentNodes.size(); k++) {
        const auto& nodes = segmentNodes[k];
        int nn = nodes.size();
        nlnd[k] = nn;
        
        // Copy node indices
        for (int i = 0; i < nn; i++) {
            ilnd(k, i) = nodes[i]; //new31: no closing off island here?
        }

        // Mark boundary nodes and check for overlap with open boundaries
        for (int ip : nodes) {
            if (isbnd[ip] == internalNode) {
                isbnd[ip] = landNode;  // overlap with open boundary (flag shifted by 1 from FORT)
            }
        }
    }

    printFormatted(ansi::blue("Read %d land boundary segments with %d total nodes"), nland, nt);
    print("Done reading mesh.");


    // Process the mesh
    ArrayOfRows<int> nodeNeighElems, nodeNeighNodes;


    //new31: nodeNeighNodes actually not used [This was a previous idea that I ended up not using. REMOVE]
    buildListsOfElementNeighbors(elnode, i34, isbnd, nElements, nNodes, nodeNeighElems, nodeNeighNodes);
    AdjacencyList adjList = buildAdjacencyList(elnode, i34, nodeNeighElems, nElements);

    Array2D<int> js(4, 1, -1);
    Array2D<int> ic3(4, nElements, -1);
    Array2D<int> isdel(2, 1, -1); // We still don't know the number of sides
    Array2D<int> isidenode(2, 1, -1); // We still don't know the number of sides
    buildElementSideElementTable(elnode, i34, nodeNeighElems, nElements, nNodes, 
                                 elside, isdel, ic3, isidenode, nSides);

    reorderElementsCounterClockwise(nNodes, isbnd, nodeNeighElems, elnode, i34, ic3);

    // This function must be called after reorderElementsCounterClockwise. In general, the order
    // of functions is important in this section.
    buildListsOfNodeNeighbors(elnode, i34, isbnd, nElements, nNodes, nodeNeighElems, nodeNeighNodes);

    idx_t nvtxs = nElements;  // number of vertices (elements in our case)
    std::vector<idx_t> partElements(nvtxs);  // array to store partition numbers
    if (nPartitions > 1) {
        printFormatted(ansi::green("Partitioning mesh using METIS into %d partitions, nElements = %d"), nPartitions, nElements);

        idx_t ncon = 1;          // number of balancing constraints
        
        // METIS options
        idx_t options[METIS_NOPTIONS];
        METIS_SetDefaultOptions(options);
        
        printFormatted(ansi::green("Partitioning mesh using METIS into %d partitions"), nPartitions);
        // Call METIS directly with adjList's data
        idx_t objval;
        int ret = METIS_PartGraphKway(
            &nvtxs,
            &ncon,
            adjList.xadj.data(),     // Use directly from adjList
            adjList.adjncy.data(),   // Use directly from adjList
            nullptr,
            nullptr,
            adjList.adjwgt.data(),   // Use directly from adjList
            &nPartitions,
            nullptr,
            nullptr,
            options,
            &objval,
            partElements.data()
        );

        if (ret != METIS_OK) {
            throw std::runtime_error("METIS partitioning failed");
        }

        printFormatted(ansi::green("METIS partitioning completed with Edge cut ratio: %f"), objval / float(adjList.ntedge));
    }
    else {
        printFormatted(ansi::green("No partitioning"));
        std::fill(partElements.begin(), partElements.end(), 0);  // All elements in partition 0
    }

    bool reorderPartitions = false; //never re-order for efficiency
    if (reorderPartitions) {
        printFormatted(ansi::yellow("Reordering %d partitions"), nPartitions);
        for (int ipart = 0; ipart < nPartitions; ipart++) {
            progressBar("Reordering partition nodes", ipart, nPartitions, ansi::YELLOW, 20);
            reorderPartitionNodes(partElements, adjList, ipart);
        }
    }

    // Assigns nodes and sides also to different partitions (based on 1 of surrounding elem).
    std::vector<int> partNodes;
    std::vector<int> partSides;

    partitionNodesAndSides(nElements, nNodes, nSides, elnode, i34, ic3, isdel, partElements, nodeNeighElems, partNodes, partSides);


    // Count per-partition sizes for GPU allocation
    std::vector<int> numPartElements(nPartitions, 0);
    std::vector<int> numPartNodes(nPartitions, 0);
    std::vector<int> numPartSides(nPartitions, 0);
    std::vector<int> numPartBoundaryNodes(nPartitions, 0);
    std::vector<int> numPartBoundarySides(nPartitions, 0);

    countPartitionSizes(
        nPartitions, nElements, nNodes, nSides,
        partElements, partNodes, partSides,
        isbnd, isidenode,
        iond, nond, nope, ilnd, nlnd, nland,
        numPartElements, numPartNodes, numPartSides,
        numPartBoundaryNodes, numPartBoundarySides);
printFormatted(ansi::green("******numPartElements = %d"), numPartElements[0]);
printFormatted(ansi::green("******numPartNodes = %d"), numPartNodes[0]);
printFormatted(ansi::green("******numPartSides = %d"), numPartSides[0]);
printFormatted(ansi::green("******numPartBoundaryNodes = %d"), numPartBoundaryNodes[0]);
printFormatted(ansi::green("******numPartBoundarySides = %d"), numPartBoundarySides[0]);
    // Read the longitude and latitude of the nodes if the file is present
    Array2D<double> nodeCoords_ll(0, 0);
    if (filename_ll != "" && ncor > 0) {
        
        printFormatted(ansi::green("Reading longitude and latitude from %s"), filename_ll.c_str());
        
        std::ifstream file_ll(filename_ll);
        if (file_ll.is_open()) {
            nodeCoords_ll.resize(2, nNodes);  // [lon, lat]
            std::string line;

            std::getline(file_ll, line); // Skip the first line

            // Read the number of nodes
            std::getline(file_ll, line); // 
            std::istringstream iss(line);
            int tmp_nNodes, tmp_nElements;
            iss >> tmp_nElements >> tmp_nNodes;

            if (tmp_nNodes != nNodes) {
                throw std::runtime_error("Number of nodes in the .ll file does not match the number of nodes in the .gr3 file");
            }

            if (tmp_nElements != nElements) {
                throw std::runtime_error("Number of elements in the .ll file does not match the number of elements in the .gr3 file");
            }

            // Read the longitude and latitude of the nodes
            double lon, lat, dummyZ;
            int dummyIdx;
            for (int i = 0; i < nNodes; i++) {
                progressBar("Reading longitude and latitude", i, nNodes, ansi::GREEN, 20);

                std::getline(file_ll, line);
                std::istringstream iss(line);
                iss >> dummyIdx >> lon >> lat >> dummyZ;

                nodeCoords_ll(0, i) = lon;
                nodeCoords_ll(1, i) = lat;
            }

        } //file_ll.is_open

        print("");
        printFormatted(ansi::green("Read longitude and latitude"));

    }
   
    return std::make_tuple(
        toPyArray(i34),
        toPyArray(partElements),
        toPyArray(partNodes),
        toPyArray(partSides),
        toPyArray(elnode),
        toPyArray(elside),
        toPyArray(nodeCoords),
        toPyArray(nodeCoords_ll),
        toPyArray(ic3),
        toPyArray(isdel),
        toPyArray(isidenode),
        toPyArray(isbnd),
        toPyArray(nond),
        toPyArray(nlnd),
        toPyArray(iond),
        toPyArray(ilnd),
        toPyArray(nodeNeighElems),
        toPyArray(nodeNeighNodes),
        toPyArray(numPartElements),
        toPyArray(numPartNodes),
        toPyArray(numPartSides),
        toPyArray(numPartBoundaryNodes),
        toPyArray(numPartBoundarySides)

    );  
} //readHGrid


py::array_t<double> readHGridData(const std::string& filename, int nNodes, int nElements) {
/** Reads data from a horizontal grid file of format .gr3 
 * @param filename: the name of the .gr3 file
 * @return: a numpy array of shape (nNodes) containing the data */
    
    // Read the header information
    std::ifstream file(filename);
    if (!file.is_open()) throw std::runtime_error("Could not open file " + filename);

    printFormatted(ansi::green("Reading data from %s"), filename.c_str());
    std::vector<double> data(nNodes);
    std::string line;

    std::getline(file, line); // Skip the first line

    // Read the number of nodes and elements
    std::getline(file, line); 
    std::istringstream iss(line);
    int tmp_nNodes, tmp_nElements;
    iss >> tmp_nElements >> tmp_nNodes;

    if (tmp_nNodes != nNodes || tmp_nElements != nElements) {
        throw std::runtime_error("Number of nodes or elements in the .gr3 file does not match the number of nodes or elements in the .gr3 file");
    }


    // Read the data
    double dataVal, dummyX, dummyY;
    int dummyIdx;
    for (int i = 0; i < nNodes; i++) {
        progressBar("Reading horizontal grid", i, nNodes, ansi::GREEN, 20);

        std::getline(file, line);
        std::istringstream iss(line);
        iss >> dummyIdx >> dummyX >> dummyY >> dataVal;

        data[i] = dataVal;
    }
    print("");
    printFormatted(ansi::green("Read longitude and latitude"));


    return toPyArray(data);

}


/** Reads a vertical grid file from a vgrid.in file 
 * @param filename: the name of the vgrid.in file
 * @param nNodes: the number of nodes in the mesh
 * @return: a tuple containing:
 *              - the vertical coordinate type (ivcor)
 *              - the number of levels (nvrt)
 *              - the total depth (ztot)
 *              - the localized sigma coordinates (sigma_lcl)
 *              - the sigma coordinates (sigma)
 * 
 * There are two types of vertical coordinates:
 * 1. Localized sigma coordinates (ivcor = 1). In this case, the sigma coordinates are defined for each node
 * 2. SZ coordinates (ivcor = 2). In this case, the sigma coordinates are defined for each level
*/
std::tuple<py::array_t<int32_t>,     // ivcor, nvrt, nzlev, nsiglev
           py::array_t<double>,       // ztot (nvrt for ivcor=2, empty for ivcor=1)
           py::array_t<int32_t>,      // kb (nNodes for ivcor=1, empty for ivcor=2)
           py::array_t<double>,       // h_c, h_s, theta_b, theta_f (4 values for ivcor=2, empty for ivcor=1)
           py::array_t<double>,       // sigma_lcl (nvrt x nNodes for ivcor=1, empty for ivcor=2)
           py::array_t<double>,       // sigma (nvrt values for ivcor=2, empty for ivcor=1)
           py::array_t<double>,       // cs (nvrt values for ivcor=2, empty for ivcor=1)
           py::array_t<double>        // dcs (nvrt values for ivcor=2, empty for ivcor=1)
>
readVGrid(const std::string& filename, int nNodes) {

    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open vgrid file: " + filename);
    }

    // Read vertical coordinate type and number of levels
    int ivcor, nvrt;
    std::string dummy;
    file >> ivcor; //read field, stops at whitespace
    std::getline(file, dummy); //read rest of current line into string dummy (until newline)

    printFormatted(ansi::yellow("Reading vertical grid file: %s"), filename.c_str());

    if (ivcor != 1 && ivcor != 2) {
        throw std::runtime_error("Invalid vertical coordinate type. It must be 1 or 2. It is: " + std::to_string(ivcor));
    }
    
    if (ivcor == 1) {
        // Localized sigma coordinates

        file >> nvrt;
        std::getline(file, dummy);

    
        Array2D<double> sigma_lcl(nvrt, nNodes);
        std::vector<int32_t> kb(nNodes);
    
        for (int i = 0; i < nNodes; i++) {
// XXXX Are there two formats for the vgrid file? Why did I write this code?
//             int node_number;
//             file >> node_number;

//             progressBar("Reading localized sigma coordinates", i, nNodes, ansi::YELLOW, 20);

// printFormatted(ansi::yellow("node_number = %d, i = %d"), node_number, i);
//             if (node_number != i + 1) {  // node number is 1-based index, but we use 0-based indexing
//                 throw std::runtime_error("Invalid node number in vgrid file");
//             }
            
            int fortranKb;
            file >> fortranKb;
            kb[i] = fortranKb - 1;
            if (kb[i] < 0 || kb[i] >= nvrt) {
                throw std::runtime_error("Invalid kb value found");
            }
        } //for i


        for (int k = 0; k < nvrt; k++) {
            progressBar("Reading localized sigma coordinates", k, nvrt, ansi::YELLOW, 20);

            int row;
            file >> row;
            assert(row == k + 1 && "Invalid row number in vgrid file");
            for (int i = 0; i < nNodes; i++) {
                file >> sigma_lcl(k, i);
            }
        }

        print("");
        printFormatted(ansi::green("Read localized sigma coordinates"));

        return std::make_tuple(
            toPyArray(std::vector<int>{ivcor, nvrt, 0, nvrt}),
            toPyArray(std::vector<double>()),         // empty ztot 
            toPyArray(kb),                            // kb
            toPyArray(std::vector<double>{0.0, 0.0, 0.0, 0.0}),         // h_c, h_s, theta_b, theta_f
            toPyArray(sigma_lcl),                     // sigma_lcl for ivcor=1
            toPyArray(std::vector<double>()),         // empty sigma
            toPyArray(std::vector<double>()),         // empty cs
            toPyArray(std::vector<double>())          // empty dcs
        );
        
    } else if (ivcor == 2) {
        // SZ coordinates
        double h_s, h_c, theta_b, theta_f;
        int kz;

        file >> nvrt >> kz >> h_s;  
        std::getline(file, dummy); //read rest of current line into string (until newline)

        // Since kz is a number of levels and not an index, we'll call it nz
        int nz = kz;
       
        std::getline(file,  dummy);  // Skip "Z levels" comment

        int nsiglev = nvrt - nz + 1;

        if (nvrt < 2) {
            throw std::runtime_error("nvrt < 2");
        }
        if (nz < 0) {
            throw std::runtime_error("Invalid nz: " + std::to_string(nz));
        }
        if (h_s < 6.0) {
            throw std::runtime_error("h_s needs to be larger: " + std::to_string(h_s));
        }
        

        std::vector<double> sigma(nvrt);
        std::vector<double> cs(nvrt);
        std::vector<double> dcs(nvrt);
        std::vector<double> ztot(nvrt);
 
        // Read the z levels
        for (int k = 0; k < nz - 1 ; k++) {
            int level_number;
            file >> level_number >> ztot[k];

            
            if (level_number != k + 1) {  // Convert to 0-based indexing
                throw std::runtime_error("Invalid level number in vgrid file");
            }


            if (ztot[k] >= -h_s) {
                throw std::runtime_error("Illegal Z level: " + std::to_string(k) + " ztot = " + std::to_string(ztot[k]) + " h_s = " + std::to_string(h_s));
            }

            if (k > 0 && ztot[k] <= ztot[k-1]) {
                throw std::runtime_error("z-level inverted: " + std::to_string(k));
            }

            
        }
        ztot[nz - 1] = -h_s;

        // Level nz is not neccesary to be read.
        std::getline(file,  dummy);  

        // Read the sigma levels
        sigma[0] = -1.0; //bottom
        sigma[nsiglev - 1] = 0.0; //surface
        
        std::getline(file, dummy);  // Skip "S levels" comment
        // std::getline(file, dummy);  // XXXXXX WHY SOMETIMES WE NEED TO SKIP THIS LINE?


        // Read sigma level parameters
        file >> h_c >> theta_b >> theta_f >> dummy;

        std::getline(file, dummy); 

        if (h_c<5.0 || h_c>=h_s) {
            throw std::runtime_error("h_c needs to be larger to avoid 2nd type abnormality: " + std::to_string(h_c));
        }
        if (theta_b<0.0 || theta_b>1.0) {
            throw std::runtime_error("Wrong theta_b: " + std::to_string(theta_b));
        }
        if (theta_f<=0.0) {
            throw std::runtime_error("Wrong theta_f: " + std::to_string(theta_f));
        }

        // Skip the nz level
        std::getline(file, dummy); 
        
        // Read the sigma levels
        sigma[0]           = -1.0; //bottom
        sigma[nsiglev - 1] =  0.0; //surface

        for (int k = nz; k < nvrt; k++) {  //new40: k<nvrt-1 to ensure last line is not read?
            const int ksig = k - nz + 1;
            int level_number;
            file >> level_number >> sigma[ksig];
	    //new40: add getline? Jose: last line already read newline
            if (level_number != ksig + 1) {  // Convert to 0-based indexing
                throw std::runtime_error("Invalid level number in vgrid file");
            }

            if (sigma[ksig] <= sigma[ksig-1] || sigma[ksig] > 0.0 || sigma[ksig] < -1.0) {
                throw std::runtime_error("Invalid sigma levels at: " + std::to_string(ksig) + ", sigma(" + std::to_string(ksig) + ") = " + std::to_string(sigma[ksig]) + ", sigma(" + std::to_string(ksig-1) + ") = " + std::to_string(sigma[ksig-1]));
            }
       
        }

        // Compute Cs and its derivative
        for (int k = 0 ; k < nsiglev; k++) {
            cs[k] = (1.0 - theta_b)*sinh(theta_f*sigma[k])/sinh(theta_f) + 
                    theta_b*(tanh(theta_f*(sigma[k] + 0.5)) - tanh(theta_f*0.5))/2.0/tanh(theta_f*0.5);
            dcs[k] = (1.0 - theta_b)*theta_f*cosh(theta_f*sigma[k])/sinh(theta_f) + 
                    theta_b*theta_f/2.0/tanh(theta_f*0.5)/cosh(pow(theta_f*(sigma[k] + 0.5), 2.0));
        }
printf("XXXXXXXXXXXXXXXXXXXXx nz = %d, nsiglev = %d\n", kz, nsiglev);
        
        return std::make_tuple(
            toPyArray(std::vector<int>{ivcor, nvrt, kz, nsiglev}),
            toPyArray(ztot),        
            toPyArray(Array2D<int32_t>()),                              // empty kb
            toPyArray(std::vector<double>{h_c, h_s, theta_b, theta_f}), // SZ parameters
            toPyArray(Array2D<double>()),                               //  empty sigma_lcl
            toPyArray(sigma),                                           // sigma for ivcor=2
            toPyArray(cs),
            toPyArray(dcs)
        );
    } else {
        throw std::runtime_error("Invalid vertical coordinate type");
    }
}



/** Reads the wind rotation angle input file
 * @param filename: the name of the wind rotation angle input file
 * @param nNodes: the number of nodes in the mesh
 * @return: a tuple containing:
 *              - the wind rotation angle (wind_rotate_angle)
*/
py::array_t<double>
readWindRotationAngle(const std::string& filename, int nElements) {


    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open wind rotation angle file: " + filename);
    }

    std::string dummy;
    std::getline(file, dummy);
    std::getline(file, dummy); 

    std::vector<double> wind_rotate_angle(nElements);

    for (int i = 0; i < nElements; i++) {
        int node_number;
        double xtmp, ytmp, angle;

        progressBar("Reading wind rotation angle", i, nElements, ansi::BLUE, 20);

        file >> node_number >> xtmp >> ytmp >> angle;
	//new40: add getline()

        wind_rotate_angle[i] = angle*pi/180.0;
    }

    print("");
    printFormatted(ansi::blue("Read wind rotation angle"));

    return toPyArray(wind_rotate_angle);

}

PYBIND11_MODULE(test, m) {
        m.attr("__name__") = "test"; // This is the name of the module
    
    // Register exception translator
    py::register_exception_translator([](std::exception_ptr p) {
        try {
            if (p) std::rethrow_exception(p);
        } catch (const std::exception& e) {
            PyErr_SetString(PyExc_RuntimeError, e.what());
        }
    });

    m.def("readHGrid", &readHGrid, "Read a horizontal grid file");
    m.def("readVGrid", &readVGrid, "Read a vertical grid file");  
    m.def("readHGridData", &readHGridData, "Read data from a horizontal grid file");
    m.def("readWindRotationAngle", &readWindRotationAngle, "Read the wind rotation angle file");
}
