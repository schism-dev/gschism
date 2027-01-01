// Data structures to store grid related data.
// Since C++ can't have 2D arrays we use parenthetical indexing.

#ifndef _WIN32   
#include <execinfo.h>  // Linux-specific header
#include <cxxabi.h>
#endif

#include <sstream>
#include <string>
#include <regex>


inline void printStackTrace(int maxFrames = 10) {
#ifndef _WIN32
    void* array[maxFrames];
    size_t size = backtrace(array, maxFrames);
    char** strings = backtrace_symbols(array, size);
    
    std::stringstream ss;
    ss << "Stack trace:" << std::endl;

    // Regular expression to extract the mangled name
    std::regex symbol_regex(".*\\((.+)\\+.*\\).*");
    
    for (size_t i = 0; i < size; i++) {
        std::string line(strings[i]);
        std::smatch match;
        
        if (std::regex_search(line, match, symbol_regex) && match.size() > 1) {
            std::string mangled_name = match[1];
            int status;
            char* demangled = abi::__cxa_demangle(mangled_name.c_str(), nullptr, nullptr, &status);
            
            if (status == 0 && demangled) {
                line.replace(match.position(1), match.length(1), demangled);
                free(demangled);
            }
        }
        
        std::cerr << "#" << i << ": " << line << std::endl;
    }
    
    free(strings);
#endif
}

#ifdef DEBUG // Define DEBUG in your debug build configuration
#define ARRAY_BOUNDS_CHECK(i, j, sizeI, sizeJ) \
    if (i >= sizeI || j >= sizeJ || i < 0 || j < 0) { \
        printStackTrace(); \
        throw std::out_of_range("Array2D index out of bounds: (" + std::to_string(i) + ", " + std::to_string(j) + ")"); \
    }
#else
#define ARRAY_BOUNDS_CHECK(i, j, sizeI, sizeJ) // No checks in release mode
#endif



struct AdjacencyList {
    std::vector<idx_t> xadj;
    std::vector<idx_t> adjncy;
    std::vector<idx_t> adjwgt;
    idx_t ntedge;

    //destructor allowed in struct
    ~AdjacencyList() {
        xadj.clear();
        adjncy.clear();
        adjwgt.clear();
    }
};


// 2D "rectangular array class.
template <typename T>
class Array2D {
private:
    T* data; //row vector from 2D array, stored in row major order, of type 'T' (int etc)
    size_t sizeI; //# of rows
    size_t sizeJ;

public:
    //constructor, with init for members after : (inside '()') (i.e. this->sizeI=sizeI
    Array2D(size_t sizeI, size_t sizeJ, T fill = 0) : sizeI(sizeI), sizeJ(sizeJ) {
	 //malloc (C) not working for more complex type like string
        data = (T*)malloc(sizeI * sizeJ * sizeof(T));
        //function 'fill' data from start to end
        std::fill(data, data + sizeI * sizeJ, fill);
    } 

    //Overloading constructor
    Array2D(void) : data(nullptr), sizeI(0), sizeJ(0) {} 

    void resize(size_t sizeI, size_t sizeJ, T fill = 0) {
        free(data);

        data = (T*)malloc(sizeI * sizeJ * sizeof(T));
        std::fill(data, data + sizeI * sizeJ, fill);

        this->sizeI = sizeI;
        this->sizeJ = sizeJ; 
    }
    

    ~Array2D() {
        free(data);
    } 

    // Access operator (for mutable arrays) callable as function. Note the ref via '&'
    // i,j from 0, in row-major format (j varies faster)
    // new31: elnode(4,ne) would destroy cache efficiency?
    T& operator()(size_t i, size_t j) {
        ARRAY_BOUNDS_CHECK(i, j, sizeI, sizeJ); //i<sizeI

        return data[i * sizeJ + j];
    }

    // Const access operator (for immutable arrays). Last 'const' 
    // means this member function promises not to modify the Array2D object
    const T& operator()(size_t i, size_t j) const {
       ARRAY_BOUNDS_CHECK(i, j, sizeI, sizeJ);

       return data[i * sizeJ + j];
    }

    // Get dimensions
    size_t rows() const { return sizeI; }
    size_t cols() const { return sizeJ; }
    
    // Get raw data pointer
    T* data_ptr() { return data; }
    const T* data_ptr() const { return data; }
}; //Array2D

// 2D array with arbitrary length rows class.
template <typename T>
class ArrayOfRows {
private:
    T* data; //1D
    size_t sizeI; //# of rows
    size_t* rowStarts; //array

public:
    ArrayOfRows(size_t sizeI, size_t* rowLengths) : sizeI(sizeI) {
        rowStarts = (size_t*)malloc((sizeI + 1) * sizeof(size_t));

        // Compute the start index for each row
        rowStarts[0] = 0;
        for (size_t i = 1; i <= sizeI; i++) {
            rowStarts[i] = rowStarts[i-1] + rowLengths[i-1];
        }
        data = (T*)malloc(rowStarts[sizeI] * sizeof(T)); //no extra for next fictitious line

        if (data == nullptr || rowStarts == nullptr) {
            throw std::runtime_error("Failed to allocate memory for ArrayOfRows");
        }
    }

    //Alternative constructor (shorthand of above with sizeI inferred)
    ArrayOfRows(const std::vector<size_t>& rowLengths) : ArrayOfRows(rowLengths.size(), rowLengths.data()) {}

    ArrayOfRows(void): data(nullptr), sizeI(0), rowStarts(nullptr) {}

    void rebuild(const std::vector<size_t>& rowLengths) {
    // Rebuild the data structure for a new set of row lengths. It clears the old data.
        free(data);
        free(rowStarts);
        sizeI = rowLengths.size();
        rowStarts = (size_t*)malloc((sizeI + 1) * sizeof(size_t));
        rowStarts[0] = 0;
        for (size_t i = 1; i <= sizeI; i++) {
            rowStarts[i] = rowStarts[i-1] + rowLengths[i-1];
        }
        data = (T*)malloc(rowStarts[sizeI] * sizeof(T));

        if (data == nullptr || rowStarts == nullptr) {
            throw std::runtime_error("Failed to allocate memory for ArrayOfRows");
        }
    }

    ~ArrayOfRows() {
        free(rowStarts);
        free(data);
    }

    // Access operator (i,j 0-based)
    T& operator()(size_t i, size_t j) {
        assert(i < sizeI && j < rowLengths[i] && i >= 0 && j >= 0);
        return data[rowStarts[i] + j];
    }

    // Const access operator
    // new31: the order here seems right due to row major access
    // 2nd 'const': object function promises not to modify object's data members when called
    const T& operator()(size_t i, size_t j) const {
        assert(i < sizeI && j < rowLengths[i] && i >= 0 && j >= 0);
        return data[rowStarts[i] + j];
    }

    size_t rowSize(size_t i) const { return rowStarts[i+1] - rowStarts[i]; }
    size_t rows() const { return sizeI; }
    //nonzeroCount=rowStarts[sizeI] due to 0-based indexing 
    size_t nonzeroCount() const { return rowStarts[sizeI]; }
    T* data_ptr() const { return data; }
    size_t* rowStarts_ptr() const { return rowStarts; }
};
