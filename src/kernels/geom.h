// VECTOR/POINT operations ---------------------------------------------------------------------------

using Vector2 = double2; 
using Vector3 = double3;
using Point2  = double2;
using Point3  = double3;


template<typename T>
struct IsVector2 { static constexpr bool value = false; };
template<>
struct IsVector2<Vector2> { static constexpr bool value = true; };


__device__ __forceinline__ double2 operator+(const double2& a, const double2& b) {
    return make_double2(a.x + b.x, a.y + b.y);
}



__device__ __forceinline__ double2 operator+=(double2& a, const double2& b) {
    a.x += b.x;
    a.y += b.y;
    return a;
}

__device__ __forceinline__ double2 operator-(const double2& a, const double2& b) {
    return make_double2(a.x - b.x, a.y - b.y);
}


__device__ __forceinline__ double2 operator-(const double2& a) {
    return make_double2(-a.x, -a.y);
}


__device__ __forceinline__ double2 operator-=(double2& a, const double2& b) {
    a.x -= b.x;
    a.y -= b.y;
    return a;
}

__device__ __forceinline__ double2 operator*(const double2& v, const double s) {
    return make_double2(v.x * s, v.y * s);
}

__device__ __forceinline__ double2 operator*(const double s, const double2& v) {
    return v * s;  // reuse the previous operator
}

__device__ __forceinline__ double2 operator/(const double2& v, double s) {
    return make_double2(v.x / s, v.y / s);
}

__device__ __forceinline__ double norm2(const double2& v) {
    return v.x*v.x + v.y*v.y;
}

__device__ __forceinline__ double length(const double2& v) {
    return sqrt(v.x*v.x + v.y*v.y);
}

__device__ __forceinline__ double2 normalize(const double2& v) {
    assert(length(v) > 0.0 && "normalize: length = 0");
    return v / length(v);
}

__device__ __forceinline__ double dot(const double2& v, const double2& w) {
    return v.x*w.x + v.y*w.y;
}

__device__ __forceinline__ double cross(const double2& v, const double2& w) {
    return v.x*w.y - v.y*w.x;
}

__device__ __forceinline__ double2 rot90(const double2& a) {
    return make_double2(a.y, -a.x);
}

__device__ __forceinline__ double3 operator+(const double3& a, const double3& b) {
    return make_double3(a.x + b.x, a.y + b.y, a.z + b.z);
}

__device__ __forceinline__ double3 operator+=(double3& a, const double3& b) {
    a.x += b.x;
    a.y += b.y;
    a.z += b.z;
    return a;
}

__device__ __forceinline__ double3 operator-(const double3& a, const double3& b) {
    return make_double3(a.x - b.x, a.y - b.y, a.z - b.z);
}

__device__ __forceinline__ double3 operator-(const double3& a) {
    return make_double3(-a.x, -a.y, -a.z);
}

__device__ __forceinline__ double3 operator*(const double3& v, double s) {
    return make_double3(v.x * s, v.y * s, v.z * s);
}

__device__ __forceinline__ double3 operator*(double s, const double3& v) {
    return v * s;
}

__device__ __forceinline__ double3 operator/(const double3& v, double s) {
    return make_double3(v.x / s, v.y / s, v.z / s);
}

__device__ __forceinline__ double dot(const double3& v, const double3& w) {
    return v.x*w.x + v.y*w.y + v.z*w.z;
}

__device__ __forceinline__ double3 cross(const double3& a, const double3& b) {
    return make_double3(
        a.y*b.z - a.z*b.y,
        a.z*b.x - a.x*b.z,
        a.x*b.y - a.y*b.x
    );
}

__device__ __forceinline__ double norm2(const double3& v) {
    return v.x*v.x + v.y*v.y + v.z*v.z;
}

__device__ __forceinline__ double length(const double3& v) {
    return sqrt(v.x*v.x + v.y*v.y + v.z*v.z);
}

__device__ __forceinline__ double3 normalize(const double3& v) {
    assert(length(v) > 0.0 && "normalize: length = 0");
    return v / length(v);
}

__device__ __forceinline__ Vector2 toVector2(const double3& v) {
    return make_double2(v.x, v.y);
}

__device__ __forceinline__ double3 toVector3(const double2& v, double w) {
    return make_double3(v.x, v.y, w);
}

__device__ __forceinline__ Point2 toPoint2(const double3& p) {
    return make_double2(p.x, p.y);
}

__device__ __forceinline__ Point3 toPoint3(const double2& p, double z) {
    return make_double3(p.x, p.y, z);
}

__device__ __forceinline__ Vector2& toVector2(double3& v) {
    return *reinterpret_cast<Vector2*>(&v);
}


__device__ __forceinline__ Point2& toPoint2(double3& p) {
    return *reinterpret_cast<Point2*>(&p);
}

__forceinline__ __device__ double signedArea(double x1, double x2, double x3, double y1, double y2, double y3) {
  // Compute signed area formed by pts 1,2,3 (positive counter-clockwise)
  return 0.5*((x1-x3)*(y2-y3) - (x2-x3)*(y1-y3));
}

__forceinline__ __device__ double signedArea(Point2 p1, Point2 p2, Point2 p3) {
  // Compute signed area formed by pts 1,2,3 (positive counter-clockwise)
  return 0.5*((p1.x-p3.x)*(p2.y-p3.y) - (p2.x-p3.x)*(p1.y-p3.y));
}


__forceinline__ __device__ void crossProduct(double x1, double y1, double z1, double x2, double y2, double z2, double &x3, double &y3, double &z3) {
   x3 = y1*z2 - y2*z1;
   y3 = x2*z1 - x1*z2;
   z3 = x1*y2 - x2*y1;
// XXXXXX IS THIS REPEATED????
}


__forceinline__ __device__ void computeLatLon(Point3 const &p, double &rlat, double &rlon) {
// Given a 3D global point (may not be on the surface of the Earth), find its longitude and latitude in radians
//

   const double radius2 = dot(p, p);
   const double radius = sqrt(radius2);
 
   assert(radius != 0.0      && "computeLatLon: radius = 0");
   assert(p.z*p.z <= radius2 && "computeLatLon: p.z <= radius");

   rlon = atan2(p.y, p.x); // (-pi,pi]

   if (abs(rearth_pole - rearth_eq) < 1.0e-2) { // for backward compatibility
      rlat = asin(p.z/radius);
   } else {
      rlat = asin(p.z/rearth_pole);
   }
  
}


__forceinline__ __device__ Point3 computeXYZfromLatLon(double lat, double lon) {
// Compute the 3D Cartesian coordinates from the latitude and longitude
// Inputs:
//        lat: latitude in radians
//        lon: longitude in radians
// Output:
//        x, y, z: 3D Cartesian coordinates

   double sin_lat, cos_lat, sin_lon, cos_lon;

   assert(lat >= -pi/2.0 && lat <= pi/2.0 && "computeXYZfromLatLon: lat out of range");
   assert(lon >= -pi     && lon <= pi &&     "computeXYZfromLatLon: lon out of range");

   sincos(lat, &sin_lat, &cos_lat); //intrinsic CUDA function
   sincos(lon, &sin_lon, &cos_lon);

   const double x = rearth_eq*cos_lat*cos_lon;
   const double y = rearth_eq*cos_lat*sin_lon;
   const double z = rearth_pole*sin_lat;

   return make_double3(x, y, z);
}

// ----------------------------- Frames -----------------------------

// Frames are used to transform vectors between different coordinate systems.
// They are templated in such a way that when ics==1, they have (most likely) no overhead.
template<int ICS>
struct Frame {};

template<>
struct Frame<1> {
   __forceinline__ __device__ void update(double, double) {}
   __forceinline__ __device__ Vector3 G2L(Vector3 vi) const { return vi; }
   __forceinline__ __device__ Vector3 L2G(Vector3 vi) const { return vi; }
   __forceinline__ __device__ Vector2 projHorVec(Vector2 v, const Frame<1>&) const { return v; }
   __forceinline__ __device__ Vector3 nUp(void)         const { return {0.0, 0.0, 0.0}; }
   __forceinline__ __device__ Vector3 nZonal(void)      const { return {0.0, 0.0, 0.0}; }
   __forceinline__ __device__ Vector3 nMeridional(void) const { return {0.0, 0.0, 0.0}; }
};

template<>
struct Frame<2> {
   // Column 0 (East):  (-sin_lon, cos_lon, 0)              - store 2 values, t20=0 implicit
   // Column 1 (North): Normalized oblate ellipsoid vector  - store 3 values
   // Column 2 (Up):    cross(col0, col1)                   - recomputed on demand
    double t00, t10;        // col0 (t20=0 implicit)
    double t01, t11, t21;   // col1

   __device__ void update(double lat, double lon) { // XXX use lat, lon instead of ar1, ar2?

      //new40: these checks are unnecessary
      assert(lat >= -pi/2.0 && lat <= pi/2.0 && "GRID: lat out of range");
      assert(lon >= -pi     && lon <= pi     && "GRID: lon out of range");

      double sin_lon, cos_lon, sin_lat, cos_lat;
      sincos(lon, &sin_lon, &cos_lon); // These functions are faster than sin(ar1) and cos(ar1).
      sincos(lat, &sin_lat, &cos_lat);

      t00 = -sin_lon;
      t10 =  cos_lon;
      t01 = -cos_lon*sin_lat;
      t11 = -sin_lon*sin_lat;
      t21 = (rearth_pole/rearth_eq)*cos_lat;

      const double col1_norm = sqrt(t01*t01 + t11*t11 + t21*t21);
      assert (col1_norm != 0.0 && "GRID: col1_norm=0");

      const double col1_norm_inv = 1.0/col1_norm;
      t01 = t01*col1_norm_inv;
      t11 = t11*col1_norm_inv;
      t21 = t21*col1_norm_inv;

      // The 3rd column (col2) is the cross product of the first two and is computed when needed.


   }

   __forceinline__ __device__ void print(void) const {
      printf("frame = [%.16f, %.16f, %.16f, %.16f, %.16f]\n", t00, t10, t01, t11, t21);
   }

   __forceinline__ __device__ void getCol2(double &t02, double &t12, double &t22) const {
      // cross(col0, col1), with t20=0 implicitly:
      // |  i       j       k   |
      // | t00     t10      0   |
      // | t01     t11     t21  |
      t02 =  t10*t21;
      t12 = -t00*t21;
      t22 =  t00*t11 - t10*t01;
   }


   __forceinline__ __device__ Vector2 projHorVec(Vector2 const &vec0, Frame<2> const &frameout) const {
   // Transforms a horizontal vector from one frame to another and projects it to the new local horizontal plane.
   // Inputs:
   //        vec0: vel. in this frame;
   //        frameout: Output frame;
   // Output: 
   //        vel. in new frame  
   //
   // Projects a horizontal vector from frame 1 (this) to frame 2 (frameout),
   // discarding the z-component of the result to keep only the local horizontal
   // plane of frame 2.
   //
   // Since F1 and F2 are global-to-local rotation matrices, transforming from
   // frame 1 to frame 2 requires F2 * F1^{-1} = F2 * F1^T, as rotation matrices
   // are orthogonal. This product is computed as dot products between columns of
   // F1 and columns of F2, which is equivalent to multiplying rows of F1^T by
   // columns of F2.// 

      auto const fo = frameout; // Just an alias for the output frame.
      Vector2 res;

      // Since frame tensors are orthogonal, the transpose is the inverse. That's why the indices
      // of t and fo.t are the same.
      const double d00 = t00*fo.t00 + t10*fo.t10;
      const double d10 = t01*fo.t00 + t11*fo.t10;

      const double d01 = t00*fo.t01 + t10*fo.t11;
      const double d11 = t01*fo.t01 + t11*fo.t11 + t21*fo.t21;

      res.x = vec0.x * d00 + vec0.y * d10;
      res.y = vec0.x * d01 + vec0.y * d11;

      return res;
   }

   __forceinline__ __device__ Vector3 G2L(Vector3 const &vi) const {
      Vector3 vo;
      double t02, t12, t22;

      // Compute the 3rd column of the frame tensor
      getCol2(t02, t12, t22);

      vo.x = vi.x*t00 + vi.y*t10;
      vo.y = vi.x*t01 + vi.y*t11 + vi.z*t21;
      vo.z = vi.x*t02 + vi.y*t12 + vi.z*t22;

      return vo;
   
   }

   __forceinline__ __device__ Vector3 L2G(Vector3 const &vi) const {
      Vector3 vo;
      double t02, t12, t22;

   // Compute the 3rd column of the frame tensor
      getCol2(t02, t12, t22);

      // F * vi (non-transposed, so we use rows of F)
      vo.x = vi.x*t00 + vi.y*t01 + vi.z*t02;
      vo.y = vi.x*t10 + vi.y*t11 + vi.z*t12;
      vo.z =            vi.y*t21 + vi.z*t22;  // t20=0 term dropped

      return vo;
   }

   // Unit vectors that define the local frame
   __forceinline__ __device__ Vector3 nUp(void) const {
      // Column 2 = cross(column0, column1)
      return { t10*t21, -t00*t21, t00*t11 - t10*t01 };
   }

   __forceinline__ __device__ Vector3 nZonal(void) const {
      // Column 0
      return { t00, t10, 0.0 };
   }

   __forceinline__ __device__ Vector3 nMeridional(void) const {
      // Column 1
      return { t01, t11, t21 };
   }

};
