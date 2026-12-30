// ----------------------------- Turbulence -----------------------------



constexpr double veg_cfk   = 0.07; //Shimizu & Tsujimoto (1994)
constexpr double veg_cfpsi = 0.16;


template<TurbulenceModel Model>
struct Turbulence {
   __device__ void setDiffLimits(double, double) { /* The default implementation does nothing */ };

   __device__ void init(Node *node) {
      for (int k = 0; k < nvrt; k++) {
         node->dfv[k] = dfv0;
         node->dfh[k] = dfh0;
      }
   }
};   

// GLS turbulence model
template<>
struct Turbulence<TurbulenceModel::GLS> {
   using enum TurbulenceSubmodel;
   using enum StabilityModel;

   double tke[nvrt];    // TKE
   double mxl[nvrt];    // mixing length for GLS
   double nu_tke[nvrt]; // Vertical diffusivity for TKE 
   double nu_phi[nvrt]; // Vertical diffusivity for generic length scale variable (phi)

   double diffmin;  // from diffmin.gr3
   double diffmax;  // from diffmax.gr3
   
   __device__ void setDiffLimits(double lo, double hi) {
      diffmin = lo;
      diffmax = hi;
   }

   // Fortran cold start: q2 = q2min, xl = xlmin2, dfq1 = dfq2 = diffmin.
   // Call after setDiffLimits. depth is the node depth used by xlmin2.
   // Implemented in turbulence.cu
   __device__ void init(Node *node);


   __device__ __forceinline__ constexpr double cpsi1() const {
      if      constexpr (turbSubmodel == MellorYamada)   return 0.9;
      else if constexpr (turbSubmodel == KL)             return 0.9;
      else if constexpr (turbSubmodel == KE)             return 1.44;
      else if constexpr (turbSubmodel == KW)             return 0.555;
      else if constexpr (turbSubmodel == UmlaufBurchard) return 1.0;
      else { assert(false && "unknown submodel"); return 0.0; }
   }

   
   __device__ __forceinline__ constexpr double cpsi2() const {
      // Returns coefficient cpsi2 for the dissipation term in the GLS turbulence model
      if      constexpr (turbSubmodel == MellorYamada)   return 0.5;
      else if constexpr (turbSubmodel == KL)             return 0.5;
      else if constexpr (turbSubmodel == KE)             return 1.92;
      else if constexpr (turbSubmodel == KW)             return 0.833;
      else if constexpr (turbSubmodel == UmlaufBurchard) return 1.22;
      else { assert(false && "unknown submodel"); return 0.0; }
   }


   __device__ __forceinline__ double Fwall(Node *node, int k, double mxl_c) const;

   __device__ __forceinline__ double cpsi3(double N2) const {

      // Returns coefficient cpsi3 for the buoyancy production/dissipation term in the GLS turbulence model
      // Remember that N2 is the signed square of the Brunt-Väisälä frequency

      if constexpr(icompute_cpsi3 != 0) { assert(false && "compute_cpsi3 not implemented for icompute_cpsi3!=0"); return 0.0; }

      if constexpr (turbSubmodel == MellorYamada) {
         return 0.9;   

      } else { // Other GLS submodels


         if (N2 > 0.0) { // unstable (inverse stratification)
            return 1.0;   

         } else { // stable (regular stratification)

            if      constexpr (turbSubmodel == KL)             return 2.53;
            else if constexpr (turbSubmodel == KE)             return -0.52;
            else if constexpr (turbSubmodel == KW)             return -0.58;
            else if constexpr (turbSubmodel == UmlaufBurchard) return  0.1;
            else { assert(false && "unknown submodel"); return 0.0; }
         }

      } //if constexpr (turbSubmodel == TurbulenceSubmodel::MY)

   }

   
   __device__ __forceinline__ constexpr double rpub(void) const {
      if      constexpr (turbSubmodel == MellorYamada)   return  0.0;
      else if constexpr (turbSubmodel == KL)             return  0.0;
      else if constexpr (turbSubmodel == KE)             return  3.0;
      else if constexpr (turbSubmodel == KW)             return -1.0;
      else if constexpr (turbSubmodel == UmlaufBurchard) return  2.0;
      else { assert(false && "unknown submodel"); return 0.0; }
   }


   __device__ __forceinline__ constexpr double rmub(void) const {
      if      constexpr (turbSubmodel == MellorYamada)   return 1.0;
      else if constexpr (turbSubmodel == KL)             return 1.0;
      else if constexpr (turbSubmodel == KE)             return 1.5;
      else if constexpr (turbSubmodel == KW)             return 0.5;
      else if constexpr (turbSubmodel == UmlaufBurchard) return 1.0;
      else { assert(false && "unknown submodel"); return 0.0; }
   }


   __device__ __forceinline__ constexpr double rnub(void) const {
      if      constexpr (turbSubmodel == MellorYamada)   return  1.0;
      else if constexpr (turbSubmodel == KL)             return  1.0;
      else if constexpr (turbSubmodel == KE)             return -1.0;
      else if constexpr (turbSubmodel == KW)             return -1.0;
      else if constexpr (turbSubmodel == UmlaufBurchard) return -0.67;
      else { assert(false && "unknown submodel"); return 0.0; }
   }


   __device__ __forceinline__ constexpr double schk(void) const {
      if      constexpr (turbSubmodel == KL)             return 2.44;
      else if constexpr (turbSubmodel == KE)             return 1.0;
      else if constexpr (turbSubmodel == KW)             return 2.0;
      else if constexpr (turbSubmodel == UmlaufBurchard) return 0.8;
      else { assert(false && "schk not set for this submodel"); return 0.0; }
   }


   __device__ __forceinline__ constexpr double schpsi(void) const {
      if      constexpr (turbSubmodel == KL)             return 2.44;
      else if constexpr (turbSubmodel == KE)             return 1.3;
      else if constexpr (turbSubmodel == KW)             return 2.0;
      else if constexpr (turbSubmodel == UmlaufBurchard) return 1.07;
      else { assert(false && "schpsi not set for this submodel"); return 0.0; }
   }


   __device__ __forceinline__ constexpr double tkemin(void) const {
      if constexpr (turbSubmodel == MellorYamada || turbSubmodel == KL)
         return 5.0e-6;
      else
         return 7.6e-6; // Warner et al., OM 2005
   }


   __device__ __forceinline__ constexpr double psimin(void) const {
      if constexpr (turbSubmodel == MellorYamada || turbSubmodel == TurbulenceSubmodel::KL)
         return 1.0e-8;
      else
         return 1.0e-12; // Warner et al., OM 2005
   }

   __device__ __forceinline__ constexpr double epsmin(void) const {
      return 1.0e-12;  // GOTM/SCHISM default; floor for dissipative length cap
   }

   __device__ __forceinline__ double mxlmin(double depth) const;

   
   __device__ __forceinline__ double N2_c(Node *node, int k) const;

   __device__ __forceinline__ double N2(Node *node, int k) const;


   __device__ __forceinline__ double vegTurbProduction(Node *node, int k) const;

   __device__ void computeDiffusivities(Node *node);

   __device__ __forceinline__ double maxMixingLength(Node *node, int k) const;


   // Conversions between the generic length-scale variable Phi and the mixing length mxl.
   __device__ __forceinline__ double phiFromMxl(double tke, double mxl) const {
      return pow(cmiu0, rpub()) * pow(tke, rmub()) * pow(mxl, rnub());
   }


   __device__ __forceinline__ double mxlFromPhi(double tke, double phi) const {
      return pow(phi * pow(cmiu0, -rpub()) * pow(tke, -rmub()), 1.0/rnub());
   }

}; //End Turbulence<TurbulenceModel::GLS>
