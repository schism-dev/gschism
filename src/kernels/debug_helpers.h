// Optional geometry stroke dump (btrack / walk debugging). Not on the time-step hot path.
// Assumes Side forward-declared (meshdata.h). Bodies in debug_helpers.cu.

__device__ extern double *debugPlot;
__device__ extern int *debugPlotIdx;
__device__ extern int debugPlotMutex;

__device__ void lock(int *mutex);
__device__ void unlock(int *mutex);

__device__ void addDebugPlot(Vector3 x1, Vector3 x2, unsigned int color = 0xFF0000,
                             char marker = 'o', int width = 1, int dashLen = 0, int label = -1);
__device__ void addDebugPlot(Vector2 x1, Vector2 x2, unsigned int color = 0xA0A0A0,
                             char marker = 'o', int width = 1, int dashLen = 0, int label = -1);

void showPoints(Point3 x1, Point3 x2, int jlev, const Side *origSide,
                unsigned int color = 0x0000FFu, char marker = 'o', int width = 1,
                int dashLen = 0, int label = -1);
