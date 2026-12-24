// ----------------------------- Transport -----------------------------

enum class TransportModel : int {
   None   = 0,
   Upwind = 1, // local fallback for elements that are too shallow to use TVD or WENO or explicitly marked as such in tvd.prop
   TVD    = 3,
   WENO   = 4,
};

// Calculates the transport model based on the number of tracers and the chosen transport method
constexpr TransportModel transportModel =
   (ntracers == 0 || itr_met == 0)
      ? TransportModel::None
      : static_cast<TransportModel>(itr_met);

enum { tvdSB, tvdVL, tvdMM, tvdOS };
constexpr int typeTVD = tvdVL;

__device__ __forceinline__ double fluxLim(double upwindRatio) {
// Flux limiter functions used in TVD schemes

   if constexpr (typeTVD == tvdSB)
      return max(0.0, max(min(1.0, 2.0*upwindRatio), min(2.0, upwindRatio)));
   else if constexpr (typeTVD == tvdVL)
      return (upwindRatio + abs(upwindRatio)) / (1.0 + abs(upwindRatio));
   else if constexpr (typeTVD == tvdMM)
      return max(0.0, min(1.0, upwindRatio));
   else if constexpr (typeTVD == tvdOS)
      return max(0.0, min(2.0, upwindRatio));
   else {
      assert(false && "TVD limiter not defined");
      return 0.0;
   }
}

struct TransportSideBase {
   double Qh[nvrt]; // Horizontal advection flux at each vertical level
};

struct TransportElemBase {
   
};

template<TransportModel Model>
struct TransportElem: public TransportElemBase {};


template<>
struct TransportElem<TransportModel::None>: public TransportElemBase {
   // No transport scratch (no Qv, inflow, prevTraces, ...).
   __device__ __forceinline__ void setVerticalAdvectionFlux(int /*k*/, double /*flux*/) {
      // Do nothing.
   }
};

// Members and functions shared by Upwind and TVD (TVD is upwind plus a flux limiter).
struct TransportElemUpwindBase: public TransportElemBase {
   double maxDt;             // Upwind: maximum allowed sub-time step, stored once per step by storeStepInflow.
                             // TVD computes its limit per level in levelMaxDt and does not store it.
   Tracers prevTraces[nvrt]; // Vertical steps: elem->tracers at the start of the step.
                             // Horizontal subcycle: second tracer buffer. It swaps roles with
                             // elem->tracers on each substep (see substepIn / substepOut).
   bool itvd;                // Read from tvd.prop; 1 = TVD allowed; 0 = always 1st order upwind
   bool firstOrder;          // 1st-order upwind this step: !itvd, or a node shallower than h_tvd.
                             // Set once per step by storeTransportStep. Depths do not change during the subcycle.

   double Qv[nvrt];          // Vertical advection flux at each vertical level

   // Upwind / downwind prism indices at face k (Qv == 0 -> upwind = k, downwind = k+1).
   __device__ __forceinline__ int upwindPrismIndex  (int k) const { return k + int(Qv[k] <  0.0); }
   __device__ __forceinline__ int downwindPrismIndex(int k) const { return k + int(Qv[k] >= 0.0); }

   // Bodies in transport.cu (Element is incomplete here).
   __device__ __forceinline__ bool use1stOrderUpwind(const Element *elem) const;
   __device__ __forceinline__ void setFirstOrder(const Element *elem); // Fills firstOrder from itvd and node depths
   __device__ __forceinline__ void savePrevTraces(const Element *elem);
   // Horizontal subcycle buffers. parity = substep & 1, the same for every element.
   // Even substeps read elem->tracers and write prevTraces; odd substeps the reverse.
   __device__ __forceinline__ const Tracers *substepIn(const Element *elem, int parity) const;
   __device__ __forceinline__ Tracers *substepOut(Element *elem, int parity);
   // Spatial jump across face k: C[k+1]-C[k]. Bed (kb) and surface (ivrt) -> 0.
   __device__ __forceinline__ double tracerJumpAtFace(const Element *elem, int k, int itr) const;
   // Time jump at prism k: C[k] - prevTraces[k].
   __device__ __forceinline__ double tracerTimeJump(const Element *elem, int k, int itr) const;
   __device__ __forceinline__ void setVerticalAdvectionFlux(int k, double Qv);
   // Sum |Q| on inflow faces into inflow[k]; set maxDt. Caller owns the buffer (member or local).
   __device__ __forceinline__ void fillInflowAndMaxDt(const Element *elem, double *inflow);
   // TVD: fill inflowDiff (N) / outflowLim (D). Upwind: no-op.
   __device__ __forceinline__ void fillInflowDiff(const Element * /*elem*/, int /*k*/, int /*parity*/) {}
   __device__ __forceinline__ void fillOutflowLim(const Element * /*elem*/, int /*k*/, int /*parity*/) {}
   // Build and solve the vertical advection tridiagonal from Qv, fluxModV1, denom.
   // Upwind passes ones; TVD passes limited coefficients. Scratch owned by the caller.
   __device__ __forceinline__ void solveVerticalTridiag(
      const Element *elem, double dt, int itr,
      const double *fluxModV1, const double *denom,
      double *alow, double *bdia, double *cupp, double *rrhs, double *soln, double *gam);
   // Unit coefficients, one solve, write into elem->tracers.
   __device__ __forceinline__ void solveVerticalUpwind(
      Element *elem, double dt, int itr,
      double *fluxModV1, double *denom,
      double *alow, double *bdia, double *cupp, double *rrhs, double *soln, double *gam);
};

template<>
struct TransportElem<TransportModel::Upwind>: public TransportElemUpwindBase {
   double inflow[nvrt];      // Inflow of tracers at each vertical level

   // Bodies in transport.cu (Element is incomplete here).
   __device__ __forceinline__ void storeStepInflow(const Element *elem); // Qh is fixed for the step: fill maxDt once
   __device__ __forceinline__ double levelMaxDt(const Element *elem, int k, int parity) const; // maxDt stored by storeStepInflow
   // Advance one tracer over dt (always upwind).
   __device__ __forceinline__ void verticalAdvect(
      Element *elem, double dt, int itr,
      double *fluxModV1, double *denom,
      double *alow, double *bdia, double *cupp, double *rrhs, double *soln, double *gam);

   // Unused by Upwind itself; declared so shared code that other models call still compiles.
   __device__ __forceinline__ double upwindRatio(const Element *, const Element *, double, int, int, int) const { return 0.0; }
   __device__ __forceinline__ double limitedFlux(const Element *, const Element *, double faceQ, int, int, int) const { return faceQ; }
};

template<>
struct TransportElem<TransportModel::TVD>: public TransportElemUpwindBase {
   // TVD2 limiter scratch per level and tracer, valid for the current substep only.
   // Written by this element; read by a neighbour when this element is upwind of the shared side.
   Tracers inflowDiff[nvrt]; // N: sum over wet inflow faces of |Q|*(C_neigh - C_this)
   Tracers outflowLim[nvrt]; // D: sum over outflow faces of phi(r)/(2r), only |r| > 1e-5

   // Fixed for the step, because Qh and the dry flags do not change during the subcycle.
   // Bit k of inflowMask[j] is set when side j, level k is an interior inflow face.
   unsigned long long inflowMask[4];
   double openBndInflow[nvrt]; // sum of |Q| on open-boundary inflow faces; same for every tracer

   // One level k per call. Levels are independent, so the kernels run one thread per element and level.
   __device__ __forceinline__ void fillInflowDiff(const Element *elem, int k, int parity); // Fills inflowDiff[k] (N) for this substep
   __device__ __forceinline__ void fillOutflowLim(const Element *elem, int k, int parity); // Fills outflowLim[k] (D); needs N at k
   __device__ __forceinline__ void storeStepInflow(const Element *elem); // Fills inflowMask and openBndInflow once per step
   __device__ __forceinline__ double levelMaxDt(const Element *elem, int k, int parity) const; // Substep limit from level k; uses the stored inflow

   // Side quantities, called on the upwind element of the side; downElem is the downwind element.
   __device__ __forceinline__ double upwindRatio(const Element *elem, const Element *downElem, double faceQ, int k, int itr, int parity) const;
   __device__ __forceinline__ double limitedFlux(const Element *elem, const Element *downElem, double faceQ, int k, int itr, int parity) const;
   // Advance one tracer over dt (upwind element, or TVD limiter iteration).
   __device__ __forceinline__ void verticalAdvect(
      Element *elem, double dt, int itr,
      double *fluxModV1, double *denom,
      double *alow, double *bdia, double *cupp, double *rrhs, double *soln, double *gam);
};


template<TransportModel Model>
struct TransportSide: public TransportSideBase {
   double Qh[nvrt]; // Horizontal advection flux at each vertical level
};
