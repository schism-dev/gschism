
template<int nc>
__device__ void tridag_sch(int n, double *a, double *b, double *c, double *rhs, double *u, double *gam);


// Simple math functions ---------------------------------------------------------------------------

__device__ __forceinline__ void solveQuadratic(double A, double B, double C, double &x1, double &x2) {
// Solves the quadratic equation A*x^2 + B*x + C = 0 and returns the two solutions in x1 and x2.
// Outputs:
//        x1: first solution
//        x2: second solution

       // Use float-specific absolute value for speed on GPU
    const double absA = fabs(A);
    const double absB = fabs(B);

    // 1. Near-linear case: a is effectively 0.
    // We use a small epsilon to prevent division by zero and handle degenerate quads.
    // This branch is almost never taken, so it won't hurt performance.
    if (absA < 1e-14 * (absB + 1e-30)) {
        const double x = -C / B;
        x1 = x;
        x2 = x;
        return;  // Degenerate case: A = 0.
    }

   const double delta = max(0.0, B*B - 4.0*A*C);

   assert(delta >= 0.0 && "solveQuadratic: negative discriminant");
   const double s = sqrt(delta);

   // Numerically stable quadratic roots:
   // q = -0.5*(B + sign(B)*sqrt(delta))
   const double q = -0.5 * (B + copysign(s, B));

   x1 = q/A;
   x2 = (fabs(q) > 1e-30) ? (C/q) : x1;   // Moving predicate.

}

template<int grade>
__device__ __forceinline__ double pow(double x);

template<>
__device__ __forceinline__ double pow<2>(double x) {
    return x*x;
}

template<>
__device__ __forceinline__ double pow<3>(double x) {
    return x*x*x;
}


__device__ __forceinline__ double clamp(double x, double minval, double maxval) {
   assert(minval <= maxval && "clamp: minval > maxval");
   return fmin(fmax(x, minval), maxval);
}

__device__ __forceinline__ int clamp(int x, int minval, int maxval) {
   assert(minval <= maxval && "clamp: minval > maxval");
   return max(minval, min(x, maxval));
}

// Polynomial class
template<int grade>
struct Polynomial {
    // Static assertion to give a clear error message at compile time
    static_assert(grade == 4, "Only 4th order polynomials are implemented");
};


// Explicit specialization for grade 4
template<>
struct Polynomial<4> {
   double a0, a1, a2, a3, a4; // Coefficients a0, a1, a2, a3, a4 for a4*x^4 + a3*x^3 + a2*x^2 + a1*x + a0

   // Constructor from coefficients
   __device__ __forceinline__ Polynomial(double a0, double a1, double a2, double a3, double a4) : a0(a0), a1(a1), a2(a2), a3(a3), a4(a4) {}

   __device__ __forceinline__ double eval(double x) const {
      return a0 + x*(a1 + x*(a2 + x*(a3 + x*a4)));
   }
};

struct CubicSpline {
   int n = 0;           // live sample count in 0..n-1
   double x[nvrt];
   double y[nvrt];
   double yp[nvrt];
   double ypp[nvrt];
};

// Cubic spline bodies in additional_math.cu
__device__ void initCubicSpline(int k1, int k2, double *x, double *y,
                                double y_top, double y_bot,
                                CubicSpline &spline);
template<typename XFunc, typename YFunc>
__device__ void initCubicSpline(int k1, int k2, XFunc getX, YFunc getY,
                                double y_top, double y_bot,
                                CubicSpline &spline);
__device__ double evalCubicSpline(const CubicSpline &spline, double z, double xmin, double xmax);
