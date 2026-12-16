// Debug plot helpers. Included from meshdata.cu after meshdata.h (Side complete) and macros.
// Wired from createMesh via debugPlot / debugPlotIdx.

__device__ double *debugPlot = nullptr;
__device__ int *debugPlotIdx = nullptr;
__device__ int debugPlotMutex = 0;

__device__ void lock(int *mutex) {
   while (atomicCAS(mutex, 0, 1) != 0); // spin until lock acquired
}

__device__ void unlock(int *mutex) {
   atomicExch(mutex, 0);
}

__device__ void addDebugPlot(Vector3 x1, Vector3 x2, unsigned int color, char marker,
                             int width, int dashLen, int label) {
// return;
   lock(&debugPlotMutex);

   bool ok = true;
   if (debugPlotIdx == nullptr) ok = false;
   if (*debugPlotIdx >= 1000000) ok = false;
   if (ok) {
      debugPlot[(*debugPlotIdx) + 0*1000000] = x1.x;
      debugPlot[(*debugPlotIdx) + 1*1000000] = x1.y;
      debugPlot[(*debugPlotIdx) + 2*1000000] = x2.x;
      debugPlot[(*debugPlotIdx) + 3*1000000] = x2.y;
      debugPlot[(*debugPlotIdx) + 4*1000000] = (double)color;
      debugPlot[(*debugPlotIdx) + 5*1000000] = (double)(((int)(unsigned char)marker & 0xFF) | ((dashLen & 0xFF) << 8) | ((width & 0xFF) << 16));
      debugPlot[(*debugPlotIdx) + 6*1000000] = (double)label;
      (*debugPlotIdx)++;
   }

   __threadfence();
   unlock(&debugPlotMutex);
}

__device__ void addDebugPlot(Vector2 x1, Vector2 x2, unsigned int color, char marker,
                             int width, int dashLen, int label) {
   addDebugPlot(toPoint3(x1, 0.0), toPoint3(x2, 0.0), color, marker, width, dashLen, label);
}

void showPoints(Point3 x1, Point3 x2, int jlev, const Side *origSide, unsigned int color,
                char marker, int width, int dashLen, int label) {
   // if ((origSide->idx == 1276362 || origSide->idx == 1276363 || origSide->idx == 1276361 || origSide->idx == 0 || origSide->idx == 9) && jlev == 48) {

   if (true) {
      x1.z = 0.0;
      x2.z = 0.0;
      Point3 X1 = origSide->frame.L2G(x1) + toPoint3(origSide->center, origSide->centerZ());
      Point3 X2 = origSide->frame.L2G(x2) + toPoint3(origSide->center, origSide->centerZ());

      addDebugPlot(X1, X2, color, marker, width, dashLen);
   }
}
