// Transport method bodies and kernels. Included from meshdata.cu after NODE macros.
// ------------------------------------------------------------
// Transport
// ------------------------------------------------------------

__device__ __forceinline__ bool TransportElemUpwindBase::use1stOrderUpwind(const Element * /*elem*/) const {
   // Flag was stored by storeTransportStep before the subcycle. Prepare reads the neighbour's flag.
   return firstOrder;
}

__device__ __forceinline__ void TransportElemUpwindBase::setFirstOrder(const Element *elem) {
   if (!itvd) {
      // Element marked upwind (itvd set at populate from tvd.prop).
      firstOrder = true;
      return;
   }

   // If any node of the element is shallow, use 1st order upwind
   firstOrder = false;
   for (int j = 0; j < elem->i34; j++) {
      if (elem->nodes[j]->htot2() < h_tvd) {
         firstOrder = true;
         return;
      }
   }
}

__device__ __forceinline__ void TransportElemUpwindBase::savePrevTraces(const Element *elem) {
   for (int k = 0; k < nvrt; k++) prevTraces[k] = elem->tracers[k];
}

__device__ __forceinline__ const Tracers *TransportElemUpwindBase::substepIn(const Element *elem, int parity) const {
   return parity ? prevTraces : elem->tracers;
}

__device__ __forceinline__ Tracers *TransportElemUpwindBase::substepOut(Element *elem, int parity) {
   return parity ? elem->tracers : prevTraces;
}

__device__ __forceinline__ double TransportElemUpwindBase::tracerJumpAtFace(
   const Element *elem, int k, int itr) const
{
   assert(k >= elem->kb && k <= ivrt && "tracerJumpAtFace: face out of range");
   if (k == elem->kb || k == ivrt) return 0.0;
   return elem->tracers[k + 1].tracer[itr] - elem->tracers[k].tracer[itr];
}

__device__ __forceinline__ double TransportElemUpwindBase::tracerTimeJump(
   const Element *elem, int k, int itr) const
{
   assert(k >= elem->kb + 1 && k <= ivrt && "tracerTimeJump: prism out of range");
   return elem->tracers[k].tracer[itr] - prevTraces[k].tracer[itr];
}

__device__ __forceinline__ void TransportElemUpwindBase::fillInflowAndMaxDt(const Element *elem, double *inflow) {
   // Compute total inflow and maximum allowed sub-time step (1st-order upwind: sum |Q| on inflow faces).
   const int kb = elem->kb;
   const int i34 = elem->i34;

   maxDt = huge_double;

   for (int k = 0; k < nvrt; k++) inflow[k] = 0.0;

   // Side records are independent of k. Open each side once, then stream Qh[k].
   for (int j = 0; j < i34; j++) {
      const Side *side = elem->sides[j];
      const auto &sideTransport = side->transport;
      const double ssign = elem->ssign[j];
      const int kbs = side->kb;

      // Count this side's flux only when water flows into the element, and the water is coming from somewhere
      // real: either a wet neighboring element, or an open boundary (Fortran: ie/=0 wet, or ie==0 and isbs>0).
      const Element *neighElem = side->otherElem(elem);
      const bool fromWetNeigh = (neighElem != nullptr && !neighElem->isDry);
      const bool fromOpenBnd  = (neighElem == nullptr && side->sideBnd != nullptr && !side->sideBnd->segment->isLand);
      if (!fromWetNeigh && !fromOpenBnd) continue;

      const int k0 = (kbs > kb) ? kbs : kb;
      for (int k = k0 + 1; k < nvrt; k++) {
         const double faceQ = sideTransport.Qh[k];
         // ssign is ±1. Inflow is ssign*faceQ < 0, and then |faceQ| = -ssign*faceQ.
         // fmax leaves outflow and zero flux at 0, with no branch.
         inflow[k] += fmax(-ssign * faceQ, 0.0);
      }
   }

   for (int k = kb + 1; k < nvrt; k++) {
      if (inflow[k] != 0.0)
         maxDt = min(maxDt, elem->volume(k - 1) / inflow[k] * (1.0 - 1.0e-6));
   }
}

__device__ __forceinline__ void TransportElem<TransportModel::Upwind>::storeStepInflow(const Element *elem) {
   // Upwind maxDt depends only on Qh and the volume. Both are fixed for the step.
   fillInflowAndMaxDt(elem, inflow);
}

__device__ __forceinline__ double TransportElem<TransportModel::Upwind>::levelMaxDt(
   const Element * /*elem*/, int /*k*/, int /*parity*/) const {
   // maxDt was stored by storeStepInflow. Every level returns it; the min is unchanged.
   return maxDt;
}

__device__ __forceinline__ void TransportElem<TransportModel::TVD>::fillInflowDiff(const Element *elem, int k, int parity) {
   // N at level k = sum over wet interior inflow faces of |Q|*(C_neigh - C_this) (Fortran psumtr).
   // Open-boundary faces are excluded (Fortran ie/=0 only). Uses this substep's input buffer.
   // Every level is zeroed, including levels at or below kb, as the per-element loop did.
   #pragma unroll
   for (int itr = 0; itr < ntracers; itr++)
      inflowDiff[k].tracer[itr] = 0.0;

   // Upwind elements never contribute r; leave N at 0.
   if (use1stOrderUpwind(elem)) return;

   const int kb = elem->kb;
   if (k <= kb) return;

   const int i34 = elem->i34;
   const Tracers cur = substepIn(elem, parity)[k];

   for (int j = 0; j < i34; j++) {
      const Side *side = elem->sides[j];
      if (k <= side->kb) continue;
      const Element *neigh = side->otherElem(elem);
      if (neigh == nullptr || neigh->isDry) continue; // interior wet only

      const double faceQ = side->transport.Qh[k];
      if (elem->ssign[j] * faceQ >= 0.0) continue; // not inflow

      const Tracers curNeigh = neigh->transport.substepIn(neigh, parity)[k];
      const double absQ = fabs(faceQ);
      #pragma unroll
      for (int itr = 0; itr < ntracers; itr++)
         inflowDiff[k].tracer[itr] += absQ * (curNeigh.tracer[itr] - cur.tracer[itr]);
   }
}

__device__ __forceinline__ double TransportElem<TransportModel::TVD>::upwindRatio(
   const Element *elem, const Element *downElem, double faceQ, int k, int itr, int parity) const {
   // Fortran up_rat_hface: r = N_up / ((C_up - C_down)*|Q|). Caller must pass the
   // upwind element as elem (and call on its transport); downElem is the downwind neighbour.
   // Zero when either prism is 1st-order upwind, or the denom is ~0 (Fortran 1.d-20).
   if (use1stOrderUpwind(elem) || downElem->transport.use1stOrderUpwind(downElem))
      return 0.0;

   const double denom = (substepIn(elem, parity)[k].tracer[itr]
                       - downElem->transport.substepIn(downElem, parity)[k].tracer[itr]) * fabs(faceQ);
   if (fabs(denom) <= 1.0e-20)
      return 0.0;

   return inflowDiff[k].tracer[itr] / denom;
}

__device__ __forceinline__ double TransportElem<TransportModel::TVD>::limitedFlux(
   const Element *elem, const Element *downElem, double faceQ, int k, int itr, int parity) const {
   // Fortran flux_mod_hface: Q * (1 - phi(r)/2 + D_up). Call on the upwind element's transport.
   const double r = upwindRatio(elem, downElem, faceQ, k, itr, parity);
   return faceQ * (1.0 - fluxLim(r) / 2.0 + outflowLim[k].tracer[itr]);
}

__device__ __forceinline__ void TransportElem<TransportModel::TVD>::fillOutflowLim(const Element *elem, int k, int parity) {
   // D at level k = sum over wet interior outflow faces of phi(r)/(2r) for |r| > 1e-5 (Fortran delta_tr).
   // This element is upwind of each such face; r from upwindRatio. Needs N at level k already filled,
   // which the same thread did just before in fillInflowDiff.
   #pragma unroll
   for (int itr = 0; itr < ntracers; itr++)
      outflowLim[k].tracer[itr] = 0.0;

   if (use1stOrderUpwind(elem)) return;

   const int kb = elem->kb;
   if (k <= kb) return;

   const int i34 = elem->i34;

   for (int j = 0; j < i34; j++) {
      const Side *side = elem->sides[j];
      if (k <= side->kb) continue;
      const Element *neigh = side->otherElem(elem);
      if (neigh == nullptr || neigh->isDry) continue; // interior wet only (r stays 0 on bnd)

      const double faceQ = side->transport.Qh[k];
      if (elem->ssign[j] * faceQ <= 0.0) continue; // not outflow

      #pragma unroll
      for (int itr = 0; itr < ntracers; itr++) {
         const double r = upwindRatio(elem, neigh, faceQ, k, itr, parity);
         if (fabs(r) > 1.0e-5)
            outflowLim[k].tracer[itr] += fluxLim(r) / (r * 2.0);
      }
   }
}

__device__ __forceinline__ void TransportElem<TransportModel::TVD>::storeStepInflow(const Element *elem) {
   // Qh and the dry flags stay fixed for the step. Record the inflow faces once.
   // levelMaxDt then only rebuilds the limited flux, which depends on the concentrations.
   static_assert(nvrt <= 64, "inflowMask uses one bit per level");

   for (int j = 0; j < 4; j++) inflowMask[j] = 0;
   for (int k = 0; k < nvrt; k++) openBndInflow[k] = 0.0;

   const int kb = elem->kb;
   const int i34 = elem->i34;

   for (int j = 0; j < i34; j++) {
      const Side *side = elem->sides[j];
      const Element *neigh = side->otherElem(elem);
      const bool fromWetNeigh = (neigh != nullptr && !neigh->isDry);
      const bool fromOpenBnd  = (neigh == nullptr && side->sideBnd != nullptr && !side->sideBnd->segment->isLand);
      if (!fromWetNeigh && !fromOpenBnd) continue;

      const double ssign = elem->ssign[j];
      const int k0 = (side->kb > kb) ? side->kb : kb;
      for (int k = k0 + 1; k < nvrt; k++) {
         const double faceQ = side->transport.Qh[k];
         if (ssign * faceQ >= 0.0) continue; // not inflow

         if (fromOpenBnd)
            openBndInflow[k] += fabs(faceQ);
         else
            inflowMask[j] |= (1ULL << k);
      }
   }
}

__device__ __forceinline__ double TransportElem<TransportModel::TVD>::levelMaxDt(
   const Element *elem, int k, int parity) const {
   // Fortran dtb from |flux_mod| on inflow faces at level k (open bnd keeps Q; interior uses limitedFlux).
   // Sign test uses tracer 0's Qmod, as Fortran flux_mod_hface(1,...). Needs all N,D filled first.
   // The inflow faces and the open-boundary |Q| were stored by storeStepInflow.
   // The element limit is the min over levels; minTransportDt takes that min with all other elements.
   if (k <= elem->kb) return huge_double;

   const int i34 = elem->i34;

   double psum[ntracers];
   #pragma unroll
   for (int itr = 0; itr < ntracers; itr++)
      psum[itr] = openBndInflow[k];

   for (int j = 0; j < i34; j++) {
      if ((inflowMask[j] & (1ULL << k)) == 0) continue;

      const Side *side = elem->sides[j];
      const Element *neigh = side->otherElem(elem);
      const double faceQ = side->transport.Qh[k];
      double qmod[ntracers];
      #pragma unroll
      for (int itr = 0; itr < ntracers; itr++)
         qmod[itr] = neigh->transport.limitedFlux(neigh, elem, faceQ, k, itr, parity);
      if (elem->ssign[j] * qmod[0] >= 0.0) continue;
      #pragma unroll
      for (int itr = 0; itr < ntracers; itr++)
         psum[itr] += fabs(qmod[itr]);
   }

   double dtLim = huge_double;
   const double vol = elem->volume(k - 1);
   #pragma unroll
   for (int itr = 0; itr < ntracers; itr++) {
      if (psum[itr] != 0.0)
         dtLim = min(dtLim, vol / psum[itr] * (1.0 - 1.0e-6));
   }
   return dtLim;
}

__device__ __forceinline__ void TransportElemUpwindBase::setVerticalAdvectionFlux(int k, double flux)
{
   Qv[k] = flux;
}

extern "C" __global__ void computeHorizAdvecFluxes(void) {


   SIDE(side)

   auto &transport = side->transport;

   for (int k = 0; k < nvrt; k++) transport.Qh[k] = -1.0e34; // Sentinel value for dry sides.

   if (side->isDry) return;

   // Fortran: is_land = (isdel(2)==0 .and. isbs<=0). Exterior + not open => Qh=0.
   // Do not rely only on sideBnd->isLand; a missing land tag would leave a wall flux.
   const bool isOpen = (side->sideBnd != nullptr && side->sideBnd->segment != nullptr
                        && !side->sideBnd->segment->isLand);
   const bool isLand = !side->isInternal() && !isOpen;
   const int kb = side->kb;

   for (int k = kb + 1; k < nvrt; k++) {
      if (isLand) {
         transport.Qh[k] = 0.0;

      } else {
         const Vector2 n = side->n; // normal vector to the side
         const double area = side->area(k); // Area of the side face.
         const double vnor1 = dot(n, side->u2[k]);
         const double vnor2 = dot(n, side->u2[k-1]);
         const double vnor_c = 0.5*(vnor1 + vnor2); // Normal velocity at the face center.

         transport.Qh[k] = area*vnor_c; 
      }

   }

}

extern "C" __global__ void storeTransportStep(void) {
   // Called once per time step, after Qh is filled. Depths and Qh stay fixed during the subcycle.
   ELEM(elem)

   elem->transport.setFirstOrder(elem);

   if (elem->isDry) return;

   elem->transport.storeStepInflow(elem);
}

extern "C" __global__ void savePrevTraces(void) {
   // Store this substep's tracers (Fortran trel_tmp = tr_el). Separate launch: fillInflowDiff,
   // upwindRatio, and the update read a neighbour's prevTraces and firstOrder flag.
   ELEM(elem)

   if (elem->isDry) return;

   elem->transport.savePrevTraces(elem);
}

extern "C" __global__ void horizontalAdvectionPrepare(int parity) {

   // Horizontal advection kernel.
   // -------------------------------

   // In this model, equations are written in such a way that concentration at time t+1 are computed from
   // *differences* of concentrations at the cell under consideration and concentrations upwind of it. 
   // (how upwind is determined depends on the scheme)
   // 
   // For the 1st order upwind scheme, "upwind concentration" at outflow faces is the concentration at the cell itself.
   // So only inflow faces contribute to the concentration change at the cell.

   // In the implementation, we do 1st order independently and then consider TVD as an additional update term computed as 
   // as a sum over all faces (inflow and outflow).
   //
   // One item per element and level: i = element * nvrt + k. Adjacent threads take adjacent levels
   // of the same element, so per-level arrays (tracers[k], Qh[k], inflowDiff[k]) are read contiguously.
   // Grid-stride loop: transport_loop.cpp launches one full wave of blocks, and any other grid also
   // covers every item. The update, minTransportDt, and finishTransportSubcycle use the same mapping.
   //
   // TVD: N = inflowDiff[k], then D = outflowLim[k] (no-ops for Upwind). D at level k needs only
   // N at level k of this element, which the same thread fills first.
   // Both read this substep's input buffer, substepIn(parity).
   // levelMaxDt runs later in minTransportDt so every neighbour's N,D are visible.

   const int numItems = mesh->ne * nvrt;
   for (int i = threadIdx.x + blockIdx.x * blockDim.x; i < numItems; i += blockDim.x * gridDim.x) {
      Element *elem = &mesh->localElemData[i / nvrt];
      const int k = i % nvrt;
      if (elem->isDry) continue;

      elem->transport.fillInflowDiff(elem, k, parity);
      elem->transport.fillOutflowLim(elem, k, parity);
   }
}

__device__ __forceinline__ void horizontalAdvectionUpdateLevel(Element *elem, int k, double dtb, int parity) {
   // Level k of one wet element, k > kb. Levels do not interact in the horizontal update.
   const int kb = elem->kb;
   auto &transport = elem->transport;
   const Tracers cur = transport.substepIn(elem, parity)[k];
   Tracers *next = transport.substepOut(elem, parity);

   Tracers adv = cur;
   const double dtbByVol = dtb / elem->volume(k - 1);

   for (int j = 0; j < elem->i34; j++) {
      const Side *side = elem->sides[j];
      if (k <= side->kb) continue;
      const double ssign = elem->ssign[j];
      const Element *neigh = side->otherElem(elem);
      const bool wetNeigh = (neigh != nullptr && !neigh->isDry);
      const bool openBnd = (!wetNeigh && side->sideBnd != nullptr && !side->sideBnd->segment->isLand);
      if (!wetNeigh && !openBnd) continue; // land / dry neighbour

      const double faceQ = side->transport.Qh[k];

      Tracers Cout;
      if (wetNeigh) {
         Cout = neigh->transport.substepIn(neigh, parity)[k];
      } else {
         // Open face. Cout is used on inflow (Fortran trel_tmp_outside, transport_TVD_imp.F90).
         // Type 0: outside = interior. Type 2: nudge to the bctides constant.
         // Type 3: nudge to the element mean of the initial nodal value at levels k and k-1.
         const BoundarySegment *segment = side->sideBnd->segment;
         const double invNodes = 1.0 / (2.0 * elem->i34);
         for (int itr = 0; itr < ntracers; itr++) {
            const double Cin = cur.tracer[itr];
            const int typ = segment->itrtype[itr];
            const double nud = segment->trobc[itr];
            if (typ == 0) {
               Cout.tracer[itr] = Cin;
            } else if (typ == 2) {
               Cout.tracer[itr] = nud*segment->trth[itr] + (1.0 - nud)*Cin;
            } else if (typ == 3) {
               double ic = 0.0;
               for (int jn = 0; jn < elem->i34; jn++)
                  ic += elem->nodes[jn]->tr0[k].tracer[itr] + elem->nodes[jn]->tr0[k - 1].tracer[itr];
               Cout.tracer[itr] = nud*(invNodes*ic) + (1.0 - nud)*Cin;
            } else {
               assert(false && "open-boundary itrtype 1 and 4 are not implemented");
               Cout.tracer[itr] = Cin;
            }
         }
      }

      const double absQ = fabs(faceQ);

      // ---- 1st-order upwind on inflow (Fortran uses |flux_adv|, sign of flux_mod) ----
      bool inflow;
      if constexpr (transportModel == TransportModel::TVD) {
         if (wetNeigh) {
            const Element *up   = (ssign * faceQ < 0.0) ? neigh : elem;
            const Element *down = (ssign * faceQ < 0.0) ? elem  : neigh;
            const double qmod0 = up->transport.limitedFlux(up, down, faceQ, k, 0, parity);
            inflow = (ssign * qmod0 < 0.0);
         } else {
            inflow = (ssign * faceQ < 0.0); // open bnd: flux_mod = Q
         }
      } else {
         inflow = (ssign * faceQ < 0.0);
      }

      if (inflow) {
         const double coef = dtbByVol * absQ;
         #pragma unroll
         for (int itr = 0; itr < ntracers; itr++)
            adv.tracer[itr] += coef * (Cout.tracer[itr] - cur.tracer[itr]);
      }

      // ---- TVD correction on all faces (skipped when h_tvd >= 1e5; r=0 on open bnd) ----
      if constexpr (transportModel == TransportModel::TVD && h_tvd < 1.0e5) {
         if (wetNeigh) {
            const Element *up   = (ssign * faceQ < 0.0) ? neigh : elem;
            const Element *down = (ssign * faceQ < 0.0) ? elem  : neigh;
            #pragma unroll
            for (int itr = 0; itr < ntracers; itr++) {
               const double r = up->transport.upwindRatio(up, down, faceQ, k, itr, parity);
               adv.tracer[itr] += dtbByVol * absQ
                  * (cur.tracer[itr] - Cout.tracer[itr])
                  * fluxLim(r) / 2.0;
            }
         }
      }
   }

   next[k] = adv;

   // Extend below bottom. The thread of level kb+1 owns the value, so it writes those levels too.
   if (k == kb + 1)
      for (int kk = 0; kk <= kb; kk++)
         next[kk] = adv;
}

extern "C" __global__ void horizontalAdvectionUpdate(double dtb, int parity) {
   // 1st-order upwind on inflow faces, plus TVD correction on all faces (Fortran L1385-1411).
   // Upwind term uses |Q|*(C_out - C); inflow test uses Qmod when TVD. TVD term is
   // |Q|*(C - C_out)*phi(r)/2 summed over every wet interior face.
   //
   // One item per element and level, grid-stride, as in horizontalAdvectionPrepare.
   // Reads substepIn(parity) of this element and its neighbours, and writes substepOut(parity).
   // The next substep reads what this one wrote, so no copy is needed between substeps.
   const int numItems = mesh->ne * nvrt;
   for (int i = threadIdx.x + blockIdx.x * blockDim.x; i < numItems; i += blockDim.x * gridDim.x) {
      Element *elem = &mesh->localElemData[i / nvrt];
      const int k = i % nvrt;
      if (elem->isDry || k <= elem->kb) continue;

      horizontalAdvectionUpdateLevel(elem, k, dtb, parity);
   }
}

extern "C" __global__ void finishTransportSubcycle(void) {
   // Called once per step, after the horizontal subcycle, only when the number of substeps is odd.
   // The last update then wrote prevTraces (substepOut of parity 0), so copy it back to elem->tracers.
   // Dry elements were not updated, and their elem->tracers is already current.
   // One item per element and level, grid-stride, as in horizontalAdvectionPrepare.
   const int numItems = mesh->ne * nvrt;
   for (int i = threadIdx.x + blockIdx.x * blockDim.x; i < numItems; i += blockDim.x * gridDim.x) {
      Element *elem = &mesh->localElemData[i / nvrt];
      const int k = i % nvrt;
      if (elem->isDry) continue;

      elem->tracers[k] = elem->transport.prevTraces[k];
   }
}

__device__ __forceinline__ void TransportElemUpwindBase::solveVerticalTridiag(
   const Element *elem, double dt, int itr,
   const double *fluxModV1, const double *denom,
   double *alow, double *bdia, double *cupp, double *rrhs, double *soln, double *gam)
{
   // Uses this element's Qv and prevTraces. Upwind: fluxModV1=1, denom=1.
   const int kb = elem->kb;
   const int nEq = nvrt - (kb + 1);

   for (int kin = 0; kin < nEq; kin++) {
      alow[kin] = 0.0;
      cupp[kin] = 0.0;
      bdia[kin] = 0.0;
   }

   for (int k = kb + 1; k < nvrt; k++) {
      const int kin = k - (kb + 1);
      const double dt_by_bigv = dt / elem->volume(k - 1);
      const double den = denom[kin];

      bdia[kin] += den;
      rrhs[kin]  = prevTraces[k].tracer[itr] * den;

      // Upper face inflow: Qv[k] < 0
      if (k != nvrt - 1 && Qv[k] < 0.0) {
         const double tmp = dt_by_bigv * fabs(Qv[k]) * fluxModV1[k];
         cupp[kin] -= tmp;
         bdia[kin] += tmp;
      }

      // Lower face inflow: Qv[k-1] > 0
      if (k - 1 != kb && Qv[k - 1] > 0.0) {
         const double tmp = dt_by_bigv * fabs(Qv[k - 1]) * fluxModV1[k - 1];
         alow[kin] -= tmp;
         bdia[kin] += tmp;
      }
   }

   tridag_sch<1>(nEq, alow, bdia, cupp, rrhs, soln, gam);
}

__device__ __forceinline__ void TransportElemUpwindBase::solveVerticalUpwind(
   Element *elem, double dt, int itr,
   double *fluxModV1, double *denom,
   double *alow, double *bdia, double *cupp, double *rrhs, double *soln, double *gam)
{
   const int kb = elem->kb;
   const int nEq = nvrt - (kb + 1);

   for (int k = 0; k < nvrt; k++) {
      fluxModV1[k] = 1.0;
      denom[k] = 1.0;
   }
   solveVerticalTridiag(elem, dt, itr, fluxModV1, denom,
                        alow, bdia, cupp, rrhs, soln, gam);
   for (int k = kb + 1; k < nvrt; k++)
      elem->tracers[k].tracer[itr] = soln[k - (kb + 1)];
}

__device__ __forceinline__ void TransportElem<TransportModel::Upwind>::verticalAdvect(
   Element *elem, double dt, int itr,
   double *fluxModV1, double *denom,
   double *alow, double *bdia, double *cupp, double *rrhs, double *soln, double *gam)
{
   solveVerticalUpwind(elem, dt, itr, fluxModV1, denom, alow, bdia, cupp, rrhs, soln, gam);
}

__device__ __forceinline__ void TransportElem<TransportModel::TVD>::verticalAdvect(
   Element *elem, double dt, int itr,
   double *fluxModV1, double *denom,
   double *alow, double *bdia, double *cupp, double *rrhs, double *soln, double *gam)
{
   // For elements in which TVD is not used, we use the simple upwind scheme.
   if (use1stOrderUpwind(elem)) {
      solveVerticalUpwind(elem, dt, itr, fluxModV1, denom, alow, bdia, cupp, rrhs, soln, gam);
      return;
   }

   // Implicit vertical TVD for one tracer.
   // Limiters depend on the unknown new concentrations, so iterate:
   //   guess column -> space/time limiters -> tridiagonal solve -> write back.
   // Stop when the increment is small, or, if it still not converged, fall back to upwind.
   //
   // Scratch (per level / per equation):
   //   rrat, phi       space ratio and flux limiter at vertical faces
   //   fluxModV1       face coefficient multiplying vertical advective fluxes
   //   srat, psi1      time ratio and temporal limiter (vs prevTraces)
   //   fluxModV2       face correction from the time limiter
   //   denom           diagonal weight fed to the tridiagonal (1 = upwind)
   //   prevTraces      concentrations at the start of this vertical step (RHS + srat)
   //   Qv              vertical face fluxes (fixed for the step)
   //   term1, term6    ||delta C|| and ||C|| for the convergence test
   constexpr int maxIter = 50;
   const int kb = elem->kb;
   const int nEq = nvrt - (kb + 1);
   double rrat[nvrt], phi[nvrt], srat[nvrt], psi1[nvrt], fluxModV2[nvrt];

   for (int iterK = 1; iterK < maxIter; iterK++) {

      for (int k = 0; k < nvrt; k++) {
         rrat[k] = 0.0;
         phi[k] = 0.0;
         fluxModV1[k] = 1.0;
         srat[k] = 0.0;
         psi1[k] = 0.0;
         fluxModV2[k] = -1.0e20; // sentinel until a same-sign face pair writes it
      }

      // For each interior face, measure tracer smoothness from upstream vs local
      // flux-weighted jumps and evaluate the flux limiter.
      for (int k = kb + 1; k < nvrt - 1; k++) {
         const int kup = upwindPrismIndex(k);

         double upstreamFlux = 0.0;
         if (Qv[kup    ] < 0.0) upstreamFlux += fabs(Qv[kup    ]) * tracerJumpAtFace(elem, kup,     itr);
         if (Qv[kup - 1] > 0.0) upstreamFlux -= fabs(Qv[kup - 1]) * tracerJumpAtFace(elem, kup - 1, itr);

         const double localFlux = -tracerJumpAtFace(elem, k, itr) * Qv[k];
         if (fabs(localFlux) > 1.0e-20) rrat[k] = upstreamFlux / localFlux;

         // XXXXXXX Fortran allows a different limiter vertically (hard-coded SB in
         // transport_TVD_imp) than horizontally (flux_lim / TVD_LIM). We use typeTVD for both.
         phi[k] = fluxLim(rrat[k]);
      }

      // Turn per-face phi(r) into the advective flux coefficient at face k.
      for (int k = kb + 1; k < nvrt - 1; k++) {
         const int kdo = downwindPrismIndex(k);
         double sumPhiOverR = 0.0;

         // Outflows from kdo (upper face up, lower face down)
         if (Qv[kdo  ] > 0.0 && fabs(rrat[kdo  ]) > 1.0e-6) sumPhiOverR += phi[kdo  ] / rrat[kdo  ];
         if (Qv[kdo-1] < 0.0 && fabs(rrat[kdo-1]) > 1.0e-6) sumPhiOverR += phi[kdo-1] / rrat[kdo-1];

         fluxModV1[k] = 1.0 + 0.5*(sumPhiOverR - phi[k]);
         assert(fluxModV1[k] >= 0.0 && "verticalAdvect: fluxModV1 < 0");
      }

      // ---- Time limiter -> fluxModV2 -> denom ----
      // For each interior face, ratio of downwind vs upwind time increments
      // (C - prevTraces), flux-weighted; psi1 = minmod clamp of that ratio.
      for (int k = kb + 1; k < nvrt - 1; k++) {
         const int kup = upwindPrismIndex(k);
         const int kdo = downwindPrismIndex(k);
         const double dCdo = tracerTimeJump(elem, kdo, itr);
         const double dCup = tracerTimeJump(elem, kup, itr);

         // Outflows from kdo, times downwind time jump
         double downwindFlux = 0.0;
         if (Qv[kdo  ] > 0.0) downwindFlux += fabs(Qv[kdo]);
         if (Qv[kdo-1] < 0.0 && kdo != kb + 1) downwindFlux += fabs(Qv[kdo - 1]);
         downwindFlux *= dCdo;

         const double upwindFlux = dCup * fabs(Qv[k]);

         if (fabs(upwindFlux) > 1.0e-20) srat[k] = downwindFlux / upwindFlux;
         psi1[k] = clamp(srat[k], 0.0, 1.0);
      }

      // Cap psi1 by a CFL-like bound when both faces of a prism have the same flow sign.
      for (int k = kb; k < nvrt; k++) {

         const int kup = upwindPrismIndex(k);
         const bool validPrism = (kup >= kb + 1 && kup <= ivrt);

         if (validPrism && Qv[kup] * Qv[kup - 1] > 0.0
             && (srat[k] > 0.0 || k == nvrt - 1 || k == kb)) {
            const double tmp = 2.0*(1.0 - 1.0e-4)*elem->volume(kup - 1)
                             / dt / fabs(Qv[k]);
            assert(tmp > 0.0 && "verticalAdvect: psi1 redo tmp <= 0");
            psi1[k] = min(1.0, tmp);
         }
      }

      // Face correction from psi1 / srat at the opposite face of the same prism.
      for (int k = kb; k < nvrt; k++) {

         const int kup = upwindPrismIndex(k);
         const bool validPrism = (kup >= kb + 1 && kup <= ivrt);

         if (validPrism && Qv[kup] * Qv[kup - 1] > 0.0) {
            const int kinIn = 2*kup - 1 - k;
            double psum = 0.0;
            if (fabs(srat[kinIn]) > 1.0e-10)
               psum = psi1[kinIn] / srat[kinIn];
            fluxModV2[k] = 0.5*(psum - psi1[k]) * fabs(Qv[k]);
         }
      }

      // Pack fluxModV2 into the tridiagonal diagonal weight for each wet prism.
      for (int k = kb + 1; k < nvrt; k++) {
         const int kin = k - (kb + 1);
         double den = 1.0;
         if (Qv[k] * Qv[k - 1] > 0.0) {
         // If in both faces of the prism the flow goes in the same direction, add the correction to the diagonal weight.
            const double dt_by_bigv = dt / elem->volume(k - 1);
            if (Qv[k] > 0.0) {
               assert(fluxModV2[k] > -1.0e10 && "verticalAdvect: fluxModV2 upper unset");
               den += dt_by_bigv * fluxModV2[k];
            }
            if (Qv[k - 1] < 0.0) {
               assert(fluxModV2[k - 1] > -1.0e10 && "verticalAdvect: fluxModV2 lower unset");
               den += dt_by_bigv * fluxModV2[k - 1];
            }
         }
         assert(den > 0.0 && "verticalAdvect: denom <= 0");
         denom[kin] = den;
      }

      solveVerticalTridiag(elem, dt, itr, fluxModV1, denom, alow, bdia, cupp, rrhs, soln, gam);

      // Test for convergence: ||C_new - C|| vs ||C|| (eps1_tvd_imp, eps2_tvd_imp).
      double absDiffC = 0.0, absC = 0.0;
      for (int kin = 0; kin < nEq; kin++) {
         const double oldC = elem->tracers[kb + 1 + kin].tracer[itr];
         const double diffC = soln[kin] - oldC;
         absDiffC += diffC*diffC;
         absC += oldC*oldC;
      }
      absDiffC = sqrt(absDiffC);
      absC     = sqrt(absC);

      for (int k = kb + 1; k < nvrt; k++) elem->tracers[k].tracer[itr] = soln[k - (kb + 1)];

      // If the absolute difference between the new and old concentrations is small enough, the solution has converged.
      if (absDiffC <= eps1_tvd_imp*absC + eps2_tvd_imp) return;
   }

   solveVerticalUpwind(elem, dt, itr, fluxModV1, denom,
                       alow, bdia, cupp, rrhs, soln, gam);
}

extern "C" __global__ void verticalAdvectionUpdate(double dt) {
   // Vertical advection for one wet element over the full step dt.
   // Horizontal subcycling is already done; Qv is fixed for this step.
   // For each tracer, transport.verticalAdvect advances the prism column:
   //   Upwind (or a TVD element marked upwind): one implicit tridiagonal with
   //   unit flux coefficients.
   //   TVD: iterate space/time limiters and the same tridiagonal until the
   //   increment is small, or fall back to upwind after 50 iterations.
   // prevTraces holds the concentrations at the start of this step (RHS and
   // the TVD time limiter).

   ELEM(elem);

   if (elem->isDry) return;

   auto &transport = elem->transport;
   transport.savePrevTraces(elem);

   double alow[nvrt], bdia[nvrt], cupp[nvrt], rrhs[nvrt], soln[nvrt], gam[nvrt];
   double fluxModV1[nvrt], denom[nvrt];

   for (int itr = 0; itr < ntracers; itr++)
      transport.verticalAdvect(elem, dt, itr, fluxModV1, denom,
                               alow, bdia, cupp, rrhs, soln, gam);

   const int kb = elem->kb;
   for (int k = 0; k <= kb; k++)
      elem->tracers[k] = elem->tracers[kb + 1];
}


// Fortran transport_TVD_imp step 3: non-advection (vertical diffusion).
// Call after verticalAdvectionUpdate(dt), before nodalTracerUpdate.
// Requires dfh set (itur!=0 path, or dfh0>0 when itur==0).
extern "C" __global__ void verticalDiffusionUpdate(double dt) {

   ELEM(elem);

   if (elem->isDry) return;

   const int kb = elem->kb;
   auto &transport = elem->transport;

   transport.savePrevTraces(elem);

   double alow[nvrt], bdia[nvrt], cupp[nvrt], rrhs[nvrt], soln[nvrt], gam[nvrt];

   for (int itr = 0; itr < ntracers; itr++) {
      const int nEq = nvrt - (kb + 1);

      for (int kin = 0; kin < nEq; kin++) {
         alow[kin] = 0.0;
         cupp[kin] = 0.0;
         bdia[kin] = 1.0;
         rrhs[kin] = 0.0;
      }

      // Prism k = kb+1 .. nvrt-1  (Fortran kbe+1 .. nvrt)
      for (int k = kb + 1; k < nvrt; k++) {
         const int kin = k - (kb + 1);
         const double dt_by_bigv = dt / elem->volume(k - 1);

         // Diffusion at upper face k (Fortran k < nvrt)
         if (k < nvrt - 1) {
            const double av_df = elem->mean(k, &Node::dfh);
            const double av_dz = 0.5 * (elem->z[k + 1] - elem->z[k - 1]);
            const double tmp   = elem->area * dt_by_bigv * av_df / av_dz;
            cupp[kin] -= tmp;
            bdia[kin] += tmp;
            // settling @ face k: if wsett<=0 bdia -= area*dt_by_bigv*wsett;
            //                     else cupp -= area*dt_by_bigv*wsett;
         }

         // Diffusion at lower face k-1 (Fortran k > kbe+1)
         if (k > kb + 1) {
            const double av_df = elem->mean(k - 1, &Node::dfh);
            const double av_dz = 0.5 * (elem->z[k] - elem->z[k - 2]);
            const double tmp   = elem->area * dt_by_bigv * av_df / av_dz;
            alow[kin] -= tmp;
            bdia[kin] += tmp;
            // settling @ face k-1: if wsett<=0 alow += ...; else bdia += ...;
         }

         // Bottom settling BC (iwsett==1, k==kbe+1): bdia += area*dt_by_bigv*wsett(kb)

         rrhs[kin] = transport.prevTraces[k].tracer[itr];
         // if (k == nvrt - 1) rrhs += area * dt_by_bigv * flx_sf;
         // if (k == kb + 1)   rrhs -= area * dt_by_bigv * flx_bt;
         // rrhs += dt * bdy_frc;
      }

      tridag_sch<1>(nEq, alow, bdia, cupp, rrhs, soln, gam);

      for (int k = kb + 1; k < nvrt; k++)
         elem->tracers[k].tracer[itr] = soln[k - (kb + 1)];
   }

   for (int k = 0; k <= kb; k++)
      elem->tracers[k] = elem->tracers[kb + 1];
}

extern "C" __global__ void nodalTracerUpdate(void) {
   NODE(node);
   if (node->isDry) return;

   for (int k = 0; k < nvrt; k++) {
      Tracers sum = {};
      double sumA = 0.0;

      for (int j = 0; j < node->numElements; j++) {
         const Element *elem = node->elements[j];
         if (elem->isDry) continue;

         // Element value at whole level kin (Fortran swild98): prisms kin and kin+1 are
         // interpolated linearly in z between their centers; surface takes the top prism,
         // the bed takes the bottom prism.
         const int kb  = elem->kb;
         const int kin = max(k, kb);
         int kLo = kin, kHi = kin + 1;
         double zrat = 0.0;  // Weight of prism kLo

         if      (kin == ivrt) { kLo = ivrt;   kHi = ivrt; }
         else if (kin == kb)   { kLo = kb + 1; kHi = kb + 1; }
         else zrat = (elem->z[kin + 1] - elem->z[kin]) / (elem->z[kin + 1] - elem->z[kin - 1]);

         const double A = elem->area;
         for (int itr = 0; itr < ntracers; itr++)
            sum.tracer[itr] += A * ((1.0 - zrat)*elem->tracers[kHi].tracer[itr] + zrat*elem->tracers[kLo].tracer[itr]);
         sumA += A;
      }

      if (sumA == 0.0) continue;
      const double invsumA = 1.0/sumA;
      for (int itr = 0; itr < ntracers; itr++)
         node->tracers[k].tracer[itr] = invsumA * sum.tracer[itr];
   }
}

__device__ __forceinline__ void atomicMinDouble(double *addr, double val) {
   // Non-negative doubles sort in the same order as their bits read as unsigned integers.
   // maxDt and the initial out value are non-negative, so one atomicMin replaces the CAS loop.
   atomicMin((unsigned long long *)addr, (unsigned long long)__double_as_longlong(val));
}

__device__ __forceinline__ double blockMin(double v) {
   __shared__ double sh[32];
   const int lane = threadIdx.x & 31;
   const int warp = threadIdx.x >> 5;
   for (int o = 16; o > 0; o >>= 1)
      v = fmin(v, __shfl_down_sync(0xffffffffu, v, o));
   if (lane == 0) sh[warp] = v;
   __syncthreads();
   if (warp == 0) {
      const int nw = blockDim.x >> 5;
      v = (lane < nw) ? sh[lane] : huge_double;
      for (int o = 16; o > 0; o >>= 1)
         v = fmin(v, __shfl_down_sync(0xffffffffu, v, o));
   }
   return v;  // only lane 0 of warp 0 is the block min
}

extern "C" __global__ void minTransportDt(double *out, int parity) {
   // This kernel finds the smallest transport substep over all wet elements.
   // Each level of each wet element computes its own limit (levelMaxDt). The kernel
   // reduces those values to one minimum and writes that minimum to out.
   // transport_loop.cpp calls this kernel, copies the minimum, and uses it as dtb.
   // horizontalAdvectionUpdate advances the tracers by dtb.
   //
   // One item per element and level, grid-stride, as in horizontalAdvectionPrepare. Each thread
   // keeps the min of its items, then the block reduces once, so there is one atomic per block.
   // transport_loop.cpp launches one full wave, a few thousand blocks, so the atomics on out stay few.
   //
   // Please notice that we cannot use the ELEM() macro here because ELEM() returns
   // when the thread index is past the last element. For the reduction mechanism, those threads still have to
   // stay in the kernel.

   double v = huge_double;

   const int numItems = mesh->ne * nvrt;
   for (int i = threadIdx.x + blockIdx.x * blockDim.x; i < numItems; i += blockDim.x * gridDim.x) {
      const Element *elem = &mesh->localElemData[i / nvrt];
      if (!elem->isDry)
         v = fmin(v, elem->transport.levelMaxDt(elem, i % nvrt, parity));
   }

   __shared__ double sh[32];
   const int lane = threadIdx.x & 31;
   const int warp = threadIdx.x >> 5;

   // Reduce the 32 values of this warp. o is the distance to the other lane.
   // The loop uses o = 16, 8, 4, 2, 1. After it, lane 0 holds the warp minimum.
   for (int o = 16; o > 0; o = o >> 1)
      v = fmin(v, __shfl_down_sync(0xffffffffu, v, o));

   if (lane == 0) sh[warp] = v;

   __syncthreads();

   // Warp 0 reduces the warp minima. A block of 64 threads has 2 warps.
   if (warp == 0) {
      const int nw = (blockDim.x + 31) >> 5;
      v = (lane < nw) ? sh[lane] : huge_double;

      for (int o = 16; o > 0; o = o >> 1)
         v = fmin(v, __shfl_down_sync(0xffffffffu, v, o));

      // out starts at 1e34. Each block writes its minimum when that value is smaller.
      if (lane == 0) atomicMinDouble(out, v);
   }
}


// Domain-integrated tracer mass (Fortran total_TR.out / swild3): wet elements only,
// vol = (z[k]-z[k-1])*area for k = kb+1 .. nvrt-1. Caller zeros sumtr[ntracers].
extern "C" __global__ void computeTotalTracerMass(double *sumtr) {
   ELEM(elem);
   if (elem->isDry) return;

   const int kb = elem->kb;
   const double area = elem->area;
   for (int k = kb + 1; k < nvrt; k++) {
      const double vol = (elem->z[k] - elem->z[k - 1]) * area;
      for (int tr = 0; tr < ntracers; tr++)
         atomicAdd(&sumtr[tr], vol * elem->tracers[k].tracer[tr]);
   }
}
