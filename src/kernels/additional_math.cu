// Math bodies (tridag, cubic spline). Included from meshdata.cu before turbulence/transport.

template<int nc>
__device__ void tridag_sch(int n, double *a, double *b, double *c, double *rhs, double *u, double *gam) {

// Solves a tridiagonal system. Adapted from Numerical Recipes in FORTRAN (pp.43).
//
// Although this is a general function, it is used only for equations on vertical levels.
// nc is the number of components in each unknown: 1 for a scalar, 2 for Vector2.
// It is not really for nc independent RHS vectors. We only use it for scalar and Vector2.
// Vector2 is stored as adjacent (x, y), so index of level j, component l is j*nc + l.
//
// a, b, c, rhs: inputs, not modified. gam: work array of length n.
// a, b, c are the three diagonals (b = main). a[0] and c[n-1] are unused.
// n: rank of the system (number of vertical levels in the 3D momentum solve).
// rhs, u: length n*nc, packed C order (n levels, nc components per level).

   assert(n >= 1       && "TRIDAG: n must be >= 1");
   assert(b[0] != 0.0  && "TRIDAG: b[0]=0");

   double bet = b[0];
   if constexpr (nc == 1) {
      u[0] = rhs[0]/bet;
   } else {
      #pragma unroll
      for (int l = 0; l < nc; l++) u[l] = rhs[l]/bet;
   }

   for (int j = 1; j < n; j++) {
      gam[j] = c[j - 1]/bet;
      bet = b[j] - a[j]*gam[j];

      assert (bet != 0.0 && "TRIDIAGONAL SOLVER: bet=0");

      if constexpr (nc == 1) {
         u[j] = (rhs[j] - a[j]*u[j - 1])/bet;
      } else {
         #pragma unroll
         for (int l = 0; l < nc; l++) {
            u[j*nc + l] = (rhs[j*nc + l] - a[j]*u[(j - 1)*nc + l])/bet;
         }
      }
   }

   // Back-substitution
   for (int j = n - 2; j >= 0; j--) {
      if constexpr (nc == 1) {
         u[j] = u[j] - gam[j + 1]*u[j + 1];
      } else {
         for (int l = 0; l < nc; l++) {
            u[j*nc + l] = u[j*nc + l] - gam[j + 1]*u[(j + 1)*nc + l];
         }
      }
   }
}



// Helper function that contains the core algorithm
template<typename XAccessor, typename YAccessor>
__device__ void initCubicSplineImpl(int k1, int k2, XAccessor getX, YAccessor getY, 
                                    double  yp_top, double  yp_bot, 
                                    CubicSpline &spline) {
   // Compute the 1st and 2nd derivatives of y = f(x) using continuous cubic splines.
   // 
   // This function uses the General expression for a C2 interpolating cubic spline (search for "C2 interpolating cubic spline" in Wikipedia)
   // This method uses the 2nd derivatives and the y values at the endpoints to generate the polynomial coefficients for each level.
   //
   // NOTE: (x,y) here are just any function y=f(x). In fact we use these splines for vertical interpolation.
   // 
   // Inputs: 
   //            n: dimension for x etc; # of data pts (>=2);
   //            getX, getY: functions to access x,y coordinates
   //            yp_top and yp_bot: 1st derivatives at x[0] and x[n-1];
   //     Output: 
   //            spline (CubicSpline): spline structure with x,y,y',y''

   const int n = k2 - k1 + 1;
   assert(n >= 2 && "CUBIC SPLINE: n < 2");
   spline.n = n;

   // Samples stored compactly in 0..n-1; k is the vertical level, kin the spline index.
   for (int k = k1, kin = 0; k <= k2; k++, kin++) {
      spline.x[kin] = getX(k);
      spline.y[kin] = getY(k);
   }

   // This is to simplify expressions later
   double *x = spline.x;
   double *y = spline.y;

   // a: lower diagonal, b: diagonal, c: upper diagonal, gam: gamma, used by the tridiagonal solver, rhs: right-hand side
   double a[nvrt], b[nvrt], c[nvrt], gam[nvrt], rhs[nvrt];

   for (int k = k1, kin = 0; k <= k2; k++, kin++) {
      if (kin == 0) {
         // Bottom level
         assert(x[kin + 1] - x[kin] != 0.0 && "CUBIC SPLINE: bottom problem");
         b[kin] = (x[kin + 1] - x[kin])/3.0;
         c[kin] = b[kin]/2.0;
         rhs[kin] = (y[kin + 1] - y[kin])/(x[kin + 1] - x[kin]) - yp_bot;

      } else if (kin == n - 1) {
         // Top level (surface)
         assert(x[kin] - x[kin - 1] != 0.0 && "CUBIC SPLINE: surface problem");
         b[kin] = (x[kin] - x[kin - 1])/3.0;
         a[kin] = b[kin]/2.0;
         rhs[kin] = -(y[kin] - y[kin - 1])/(x[kin] - x[kin - 1]) + yp_top;

      } else {
         // Intermediate levels
         assert(x[kin] - x[kin - 1] != 0.0 && x[kin + 1] - x[kin] != 0.0 && "CUBIC SPLINE: middle problem");
         b[kin] = (x[kin + 1] - x[kin - 1])/3.0;
         a[kin] = (x[kin] - x[kin - 1])/6.0;
         c[kin] = (x[kin + 1] - x[kin])/6.0;
         rhs[kin] = (y[kin + 1] - y[kin])/(x[kin + 1] - x[kin]) -
                    (y[kin] - y[kin - 1])/(x[kin] - x[kin - 1]);

      }
   }

   // Solve the tridiagonal system (compact 0..n-1)
   tridag_sch<1>(n, a, b, c, rhs, spline.ypp, gam);

   spline.yp[0] = yp_bot;
   spline.yp[n - 1] = yp_top;

   // Compute rest of 1st derivatives using the splines
   for (int k = k1 + 1, kin = 1; k < k2; k++, kin++) {
      spline.yp[kin] = (y[kin + 1] - y[kin])/(x[kin + 1] - x[kin]) -
                       (x[kin + 1] - x[kin])/6.0*(2.0*spline.ypp[kin] + spline.ypp[kin + 1]);
   }

}

// Array version
__device__ void initCubicSpline(int k1, int k2, double *x, double *y, 
                                double y_top, double y_bot, 
                                CubicSpline &spline) {
   auto getX = [x] (int k) { return x[k]; };
   auto getY = [y] (int k) { return y[k]; };
   initCubicSplineImpl(k1, k2, getX, getY, y_top, y_bot, spline);
}

// Lambda version - allows custom access patterns
template<typename XFunc, typename YFunc>
__device__ void initCubicSpline(int k1, int k2, XFunc getX, YFunc getY,
                                double y_top, double y_bot,
                                CubicSpline &spline) {
   initCubicSplineImpl(k1, k2, getX, getY, y_top, y_bot, spline);
}



__device__ double evalCubicSpline(const CubicSpline &spline, double z, double xmin, double xmax)
// xmin/xmax: usually zmax / eta_min in dens-grad (xmax is the upper clamp).
// ibot_fl matches current Fortran dens-grad (hardcoded const extrap below bottom).
{
   constexpr int ibot_fl = 1; // 0 = clamp to xmin; 1 = const y[0] below x[0]

   const int n = spline.n;
   assert(n >= 2 && "evalCubicSpline: n < 2");

   const double *x   = spline.x;
   const double *y   = spline.y;
   const double *ypp = spline.ypp;

   // xmin>xmax or const-extrap below bottom when ibot_fl!=0
   if (xmin > xmax) return y[0];

   if constexpr(ibot_fl != 0) {
      if (z < x[0]) return y[0];
   }

   double xtmp = min(z, xmax);
   if constexpr(ibot_fl == 0) xtmp = max(xtmp, xmin);

   for (int j = 0; j < n - 1; j++) {
      if (xtmp >= x[j] && xtmp <= x[j + 1]) {
         const double dx = x[j + 1] - x[j];
         const double aa = (x[j + 1] - xtmp)/dx;
         const double bb = 1.0 - aa;
         const double cc = (aa*aa*aa - aa)*dx*dx/6.0;
         const double dd = (bb*bb*bb - bb)*dx*dx/6.0;
         return aa*y[j] + bb*y[j + 1] + cc*ypp[j] + dd*ypp[j + 1];
      }
   }

   assert(false && "evalCubicSpline: failed to find interval");
   return y[0];
}
