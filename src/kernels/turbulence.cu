// Turbulence method bodies / kernels. Included from meshdata.cu after NODE macros.
__device__ __forceinline__ double Turbulence<TurbulenceModel::GLS>::N2_c(Node *node, int k) const {
   // Brunt-Väisälä frequency at the center of the layer between levels k-1 and k.
   const double rho_c = 0.5*(node->rho[k] + node->rho[k-1]);
   return (grav/rho_c)*(node->rho[k] - node->rho[k-1])/node->Dz(k);
}


__device__ __forceinline__ double Turbulence<TurbulenceModel::GLS>::N2(Node *node, int k) const {
   // Brunt-Väisälä frequency at level k.
   if (k <= node->kb || k >= ivrt) return 0.0;
   return (grav/node->rho[k])*(node->rho[k+1] - node->rho[k-1])/(node->z[k+1] - node->z[k-1]);
}


__device__ __forceinline__ double Turbulence<TurbulenceModel::GLS>::Fwall(Node *node, int k, double mxl_c) const {

   
   // Returns wall proximity function F_wall for the dissipation term in the GLS turbulence model.
   // k is the layer bottom index.



   if constexpr (turbSubmodel == MellorYamada || turbSubmodel == KL) {

      const double z_c = 0.5*(node->z[k] + node->z[k+1]);
      const double eta2 = node->eta2;
      const double depth = node->depth;

      // Distances from the layer midpoint to the surface and bottom
      const double dist_s = eta2 - z_c;
      const double dist_b = z_c + depth;

      assert(dist_s != 0.0 && dist_b != 0.0 && "Zero in proximity function");         

      return 1.0 + 1.33*pow<2>((1.0/kappa)*mxl_c/dist_b) + 0.25*pow<2>((1.0/kappa)*mxl_c/dist_s);


   } else {
      return 1.0; // Other GLS submodels

   }
}


__device__ __forceinline__ double Turbulence<TurbulenceModel::GLS>::mxlmin(double depth) const {
   // Minimum mixing length for levels below the surface.
   // Independent of psimin(); do not invert one to get the other.
   return 2.0 * tkemin() * 0.1 * max(h0, depth);
}


__device__ void Turbulence<TurbulenceModel::GLS>::init(Node *node) {
   // Whole column, including levels below kb. Matches the Fortran cold start.
   for (int k = 0; k < nvrt; k++) {
      tke[k]    = tkemin();
      mxl[k]    = mxlmin(node->depth);
      nu_tke[k] = diffmin;
      nu_phi[k] = diffmin;

      node->dfv[k] = 0.0;
      node->dfh[k] = 0.0;
   }
}


__device__ __forceinline__ double Turbulence<TurbulenceModel::GLS>::vegTurbProduction(Node *node, int k) const {

   // Returns the turbulence production due to vegetation averaged over the current layer.

   if constexpr(iveg == 1) {
      
      const double zbot = node->z[k-1]; // Bottom of the current layer.
      const double zTopCanopy = node->zTopCanopy();

      if (zbot < zTopCanopy) { // This means that the current level is within the vegetation layer, either partially or fully

         const double ztop = node->z[k];   // Top of the current layer.

         // Fraction of the current layer that is within the vegetation layer. zrat \in (0,1]
         // Where 1 means that the current level is fully within the vegetation layer.
         const double zrat = (min(zTopCanopy, ztop) - zbot)/(ztop - zbot);

         // Velocity at the top of the layer (or the top of the vegetation layer if the current level is partially within the vegetation layer).
         const Vector2 ub2_top = (1.0 - zrat)*node->u2[k-1] + zrat*node->u2[k]; // @top of canopy

         // Magnitude of the velocity at the top of the layer (or the top of the vegetation layer if the current level is partially within the vegetation layer).
         // and at the bottom of the layer.
         const double vmag_top = length(ub2_top);
         const double vmag_bot = length(node->u2[k-1]);

         // Volume-averaged velocity cubed.
         const double vmag3 = 0.5*(pow<3>(vmag_top) + pow<3>(vmag_bot));

         // Vegetation alpha at the top of the layer (or the top of the vegetation layer if the current level is partially within the vegetation layer).
         // and at the bottom of the layer.
         const double veg_alpha3D_top = (1.0 - zrat)*node->veg_alpha3D[k-1] + zrat*node->veg_alpha3D[k];
         const double veg_alpha3D_bot = node->veg_alpha3D[k-1];

         // Volume-averaged vegetation alpha cubed.
         const double veg_alpha3D = 0.5*(veg_alpha3D_top + veg_alpha3D_bot);

         return veg_alpha3D*vmag3;
      } 
      else {
         // The current level is not within the vegetation layer, so the production is 0.
         return 0.0;
      }
   } else {

      // If no vegetation, the production is 0.
      return 0.0;
   }

}


__device__ void Turbulence<TurbulenceModel::GLS>::computeDiffusivities(Node *node) {
   // Eddy viscosity/diffusivity from the algebraic stability functions (stabilityModel).
   // Writes node->dfv, node->dfh (diffusivities for momentum/tracers) and nu_tke, nu_phi (diffusivities for TKE/phi).

   const int kb = node->kb;

   for (int k = kb; k < nvrt; k++) {
      const double tke = this->tke[k];
      const double mxl = this->mxl[k];
      const double u = sqrt(tke);  // Characteristic velocity
      const double lu = mxl*u;     // Characteristic diffusivity 

      // vertical gradient of density (homogeneous Neumann boundary conditions at the surface and bottom).
      double drho_dz = 0.0;
      if (k > kb && k < ivrt) {
         drho_dz = (node->rho[k+1] - node->rho[k-1])/(node->z[k+1] - node->z[k-1]);
      }

      const double N2 =this->N2(node, k); // Brunt-Väisälä frequency

      // Tsinghua group       
      const double Gh = clamp(0.5*mxl*mxl*N2/tke, -0.28, 0.0233);

      double sh, sm, cmiu, cmiup, cmiu1, cmiu2;
      if constexpr (stabilityModel == Galperin) {
         sh = 0.49393/(1.0-34.676*Gh);
         sm = (0.39327-3.0858*Gh)/(1.0-34.676*Gh)/(1.0-6.1272*Gh);
         cmiu  = sqrt(2.0)*sm;
         cmiup = sqrt(2.0)*sh;
         cmiu1 = sqrt(2.0)*0.2;
         cmiu2 = sqrt(2.0)*0.2;

      } else if constexpr (stabilityModel == KanthaClayson) {  // Kantha and Clayson
         // Warner's paper has problem
         //  Ghp=(Gh-(Gh-0.02)**2)/(Gh+0.0233-0.04) !smoothing
         const double Ghp = Gh;  /// XXXXX needed?
         sh = 0.4939/(1.0 - 30.19*Ghp);
         sm = (0.392 + 17.07*sh*Ghp)/(1.0-6.127*Ghp);
         cmiu  = sqrt(2.0)*sm;
         cmiup = sqrt(2.0)*sh;
         cmiu1 = cmiu/schk();
         cmiu2 = cmiu/schpsi();

      } else {
         assert(false && "Unknown ASM");

      }

      node->dfv[k] = clamp(cmiu  * lu, diffmin, diffmax);
      node->dfh[k] = clamp(cmiup * lu, diffmin, diffmax);
      nu_tke[k]    = clamp(cmiu1 * lu, diffmin, diffmax);
      nu_phi[k]    = clamp(cmiu2 * lu, diffmin, diffmax);
   }
}


__device__ __forceinline__ double Turbulence<TurbulenceModel::GLS>::maxMixingLength(Node *node, int k) const {
// Compute upper bound for the turbulent mixing length based on the distance to the closest "wall" (either surface or bottom).

   const double z = node->z[k];
   const double eta2 = node->eta2;
   const double depth = node->depth;

   // Distances to the surface and bottom
   const double dist_s = eta2 - z;
   const double dist_b = z + depth;

   // Distance to the closest "wall" (either surface or bottom).  
   // In the top layer, it is the size of the layer.
   const double min_dist = (k==ivrt)?node->Dz(ivrt):min(dist_s, dist_b); 
   assert(min_dist > 0.0 && "Invalid minimum distance");

   // The limit of the mixing length is the maximum eddy that the closest "wall" allows.
   return kappa*min_dist;
}



template<TurbulenceModel turbulenceModel>
__device__ __forceinline__ void computeTurbulenceModel(Node *node);


template<>
__device__ __forceinline__ void computeTurbulenceModel<TurbulenceModel::Constant>(Node *node) { 
   // Constant turbulence model
   // Does nothing since dfv and dfh are already set  in the initialization.
}

template<>
__device__ __forceinline__ void computeTurbulenceModel<TurbulenceModel::GLS>(Node *node) { 
   // Mellor-Yamada-Galperin & Umlauf-Burchard scheme

   // Solves the following PDEs:
   //
   //    dK/dt = d/dz(nu_q2*dK/dz) + 2*(Prod - diss + Buoy)
   //    dPhi/dt = d/dz(nu_xl*dPhi/dz) + 2*(l/q2)*(cpsi1*Prod - cpsi2*Fw*diss + cpsi3*Buoy)
   //
   // Where K is TKE and Phi is the GLS generic length-scale variable, and Fw is the wall proximity function.
   // In the code we call them tke and phi. However, we don't store phi, we store mxl (mixing length).
   // They are related by the equation: Phi = cpsi2*Fw*sqrt(K/cpsi3), but it can be confusing, so be careful.
   //
   // The equations are solved using a linear *vertical* FEM formulation.
   // Elements are linear functions defined on a layer (the interval between two vertical levels).
   // The shape functions are triangular functions composed of two linear functions over consecutive intervals.
   
   
   // Get the turbulence model
   // reinterpret_cast is used to avoid stupid compiler errors.
   Turbulence<TurbulenceModel::GLS> &turb = reinterpret_cast<Turbulence<TurbulenceModel::GLS>&>(node->turb);
     
   const int kb = node->kb;
   const int nqrows = nvrt - kb - 1; // Number of rows of the tridiagonal system

   double alow_tke[nvrt], alow_phi[nvrt];
   double bdia_tke[nvrt], bdia_phi[nvrt];
   double cupp_tke[nvrt], cupp_phi[nvrt];
   double rhs_tke [nvrt], rhs_phi [nvrt];
   
   // Initialize the tridiagonal system
   for (int kin = 0; kin < nqrows; kin++) {
      alow_tke[kin]=0.0;
      bdia_tke[kin]=0.0;
      cupp_tke[kin]=0.0;
      rhs_tke [kin]=0.0; 
      alow_phi[kin]=0.0;
      bdia_phi[kin]=0.0;
      cupp_phi[kin]=0.0;
      rhs_phi [kin]=0.0; 
   }



   // For dry or 2D nodes, vertical viscosity and diffusivity are set to their minimum values.
   if (node->isDry || node->is2D()) {

      // Minimum diffusivity at each node. In some cases, it is node-dependent (read from file).
      const double diffmin = turb.diffmin;

      for (int k = 0; k < nvrt; k++) {
         turb.tke[k]    = turb.tkemin();
         turb.mxl[k]    = turb.mxlmin(node->depth);
         node->dfv[k]   = diffmin;
         node->dfh[k]   = diffmin;
         turb.nu_tke[k] = diffmin;
         turb.nu_phi[k] = diffmin;
      }

      return;
   }

   assert(node->rho[0] >= -98.0 && "Impossible: dry 2"); /// XXX JMG: Do I need to fill these centinel values?
   
   // After here we know that the node is wet and has at least 2 layers.

   double solution[nvrt], gam[nvrt];
   
   const double eta2       = node->eta2;
   const double depth      = node->depth;
   const double Cd         = node->Cd; // Drag coefficient

   constexpr double c0 = 6.50736836993; //pow(16.6, 2.0/3.0); 
   
   const double sqU2 = norm2(node->u2[kb + 1]);
   const double modTau = length(node->tau);

 

   const double cpsi1 = turb.cpsi1();
   const double cpsi2 = turb.cpsi2();
   // cpsi3 is computed later because it depends on k


   // Assemble the tridiagonal system
   // -------------------------------

   // Loop over each vertical layer (interval between two vertical levels)
   // Each interval is an element of the vertical FEM formulation.
   // Two shape functions are defined over each interval. In this function we well call them
   // p1 and p2. The derivatives of the shape functions are called d1 and d2.
   // In general, inside the loops, 1 refers to the lower level and 2 refers to the upper level.
   //
   // Each interval contributes to two rows (vertical levels) of the tridiagonal system.
   // Both systems of equations are assembled in the same loop.
   for (int k = kb + 1, kin = 0; k < ivrt; k++, kin++) {

      // Indices for the *rows* of the tridiagonal system.
      const int k1 = k - kb - 1; // Zero at k = kb + 1
      const int k2 = k - kb;     // One at k = kb + 1

      // Get the properties of the current interval.
      const double z  = node->z[k]; // bottom level of the interval
      const double dz = node->Dz(k + 1);
      
      const Vector2 du_dz_c   = (node->u2[k+1] - node->u2[k])/dz;

      // Turbulence production/dissipation terms (at the center of the interval).
      
      const double M2 = norm2(du_dz_c);              // Shear production term

      const double N2 = turb.N2_c(node, k + 1);      // Brunt-Väisälä frequency (squared, kind of... this is signed), production or dissipation term

      const double vegProd = turb.vegTurbProduction(node, k + 1);

      const double cpsi3 = turb.cpsi3(N2); 


      // Turbulence quantities at half levels (cell [c]enter)
      const double tke_1     = turb.tke[k];
      const double tke_2     = turb.tke[k+1];
      const double mxl_1     = turb.mxl[k];
      const double mxl_2     = turb.mxl[k+1];
      const double tke_c     = 0.5*(tke_1 + tke_2);
      const double mxl_c     = 0.5*(mxl_1 + mxl_2);
      const double nu_tke_c  = 0.5*(turb.nu_tke[k] + turb.nu_tke[k+1]);
      const double nu_phi_c  = 0.5*(turb.nu_phi[k] + turb.nu_phi[k+1]);
      const double dfv_c     = 0.5*(node->dfv[k]   + node->dfv[k+1]);
      const double dfh_c     = 0.5*(node->dfh[k]   + node->dfh[k+1]);
      const double Fwall_c   = turb.Fwall(node, k, mxl_c);

      // Integral of the shape function products:
      // integral of (phi_i*phi_i)dz = dz/3.0,   integral of (phi_i*phi_i+1)dz = dz/6.0
      // integral of (phi_i'*phi_i+1')dz = 1/dz, integral of (phi_i'*phi_i+1')dz = -1/dz
      const double p1p1 = dz/3.0;
      const double p1p2 = dz/6.0;
      const double d1d1 =  1.0/dz;
      const double d1d2 = -1.0/dz;

      // Production/dissipation related terms
      const double prod = dfv_c*M2 + veg_cfk*vegProd;
      const double buoy = dfh_c*N2;
      const double diss = pow<3>(cmiu0)*sqrt(tke_c)/mxl_c*dz/6.0; //diss/k



      // Equation for tke
      // ---------------

      // First row (of the two rows that the interval contributes to)
      bdia_tke[k1] += p1p1 + dt*d1d1*nu_tke_c;
      cupp_tke[k1] += p1p2 + dt*d1d2*nu_tke_c;
      rhs_tke [k1] += p1p1*tke_1 + p1p2*tke_2;


      if(prod + buoy >= 0.0) { // Net production
         rhs_tke[k1] += dt*dz/2.0*(prod + buoy);
      } else { // Net dissipation
         const double tmp = dt*dz/6.0*(prod + buoy)/tke_c;
         bdia_tke[k1] -= 2.0*tmp;
         cupp_tke[k1] -= tmp;
      }      
      
      bdia_tke[k1] += 2.0*dt*diss;
      cupp_tke[k1] += dt*diss;
      
  
      // Second row (of the two rows that the interval contributes to)
      bdia_tke[k2] += p1p1 + dt*d1d1*nu_tke_c;
      alow_tke[k2] += p1p2 + dt*d1d2*nu_tke_c;
      rhs_tke [k2] += p1p1*tke_2 + p1p2*tke_1;

      if (prod + buoy >= 0.0) { // Net production
         rhs_tke[k2] += dt*dz/2.0*(prod+buoy);
      } else { // Net dissipation
         const double tmp = dt*dz/6.0*(prod + buoy)/tke_c;
         bdia_tke[k2] -= 2.0*tmp;
         alow_tke[k2] -= tmp;
      }
      
      bdia_tke[k2] += 2.0*dt*diss;
      alow_tke[k2] += dt*diss;


      // Equation for xl
      // ---------------

      const double rpub = turb.rpub();
      const double rmub = turb.rmub();
      const double rnub = turb.rnub();
      const double psi_1 = turb.phiFromMxl(tke_1, mxl_1); 
      const double psi_2 = turb.phiFromMxl(tke_2, mxl_2); 
      const double psi_c = 0.5*(psi_1 + psi_2);

      // Production/dissipation related terms
      const double prod_phi = cpsi1*dfv_c*M2 + veg_cfpsi*vegProd;
      const double buoy_phi = cpsi3*dfh_c*N2;
      const double diss_phi = cpsi2*Fwall_c*pow<3>(cmiu0)*sqrt(tke_c)/mxl_c*dz/6.0; //diss/k

      bdia_phi[k1] += p1p1 + dt*d1d1*nu_phi_c;
      cupp_phi[k1] += p1p2 + dt*d1d2*nu_phi_c;
      rhs_phi [k1] += p1p1*psi_1 + p1p2*psi_2;

      if (prod_phi + buoy_phi >= 0.0) { // Net production
         rhs_phi[k1] += dt*dz/2.0*(prod_phi + buoy_phi)*psi_c/tke_c;
      } else { // Net dissipation
         const double tmp = dt*dz/6.0*(prod_phi + buoy_phi)/tke_c;
         bdia_phi[k1] -= 2.0*tmp;
         cupp_phi[k1] -= tmp;
      }

      // Production/dissipation terms
      bdia_phi[k1] += 2.0*dt*diss_phi;
      cupp_phi[k1] += dt*diss_phi;
 

      // row k2 (upper)
      bdia_phi[k2] += p1p1 + dt*d1d1*nu_phi_c;
      alow_phi[k2] += p1p2 + dt*d1d2*nu_phi_c;
      rhs_phi [k2] += p1p1*psi_2 + p1p2*psi_1;

      if (prod_phi + buoy_phi >= 0.0) { // Net production
         rhs_phi[k2] += dt*dz/2.0*(prod_phi + buoy_phi)*psi_c/tke_c;
      } else { // Net dissipation
         const double tmp = dt*dz/6.0*(prod_phi + buoy_phi)/tke_c;
         bdia_phi[k2] -= 2.0*tmp;
         alow_phi[k2] -= tmp;
      }

      // Production/dissipation terms
      bdia_phi[k2] += 2.0*dt*diss_phi;
      alow_phi[k2] += dt*diss_phi;

   }

   // BC
   bdia_phi[0]          += kappa * turb.rnub() * dt * turb.nu_phi[kb + 1] / turb.mxl[kb + 1];
   bdia_phi[nqrows - 1] += kappa * turb.rnub() * dt * turb.nu_phi[ivrt]   / turb.mxl[ivrt];


   // Solves for tke.
   tridag_sch<1>(nqrows, alow_tke, bdia_tke, cupp_tke, rhs_tke, solution, gam);


   // B.C. (computed using values from previous time except wind)
   const double tkesrf = max(0.5*c0*modTau,  turb.tkemin()); // Eq. (10) of Zhang & Baptista (2008)
   const double tkebot = max(0.5*c0*Cd*sqU2, turb.tkemin());


   // Update TKE.
   turb.tke[kb]     = tkebot;
   turb.tke[kb + 1] = tkebot;
   turb.tke[ivrt]   = tkesrf;
   for (int k = kb + 2, kin = 1; k < ivrt; k++, kin++) {
      turb.tke[k] = max(solution[kin], turb.tkemin());
// printf("tke[%d]: %f, solution[%d]: %f\n", k, turb.tke[k], kin, solution[kin]);   
   }



 
   // Solves for phi.
   tridag_sch<1>(nqrows, alow_phi, bdia_phi, cupp_phi, rhs_phi, solution, gam);


   // B.C. for the mixing lengths: Bottom and surface (T. Guérin)
   const double mxlbot = max(turb.mxlmin(depth), kappa*min(2.5, xlsc0*node->Dz(kb + 1))); //"2.5" to prevent over-mixing
   const double mxlsrf = max(turb.mxlmin(depth), xlsc0*node->Dz(ivrt)*kappa);

   turb.mxl[kb+1] = mxlbot;
   turb.mxl[ivrt] = mxlsrf;
   for (int k = kb + 2, kin = 1; k < ivrt; k++, kin++) {
      turb.mxl[k] = turb.mxlFromPhi(turb.tke[k], max(solution[kin], turb.psimin()));

      const double N2 = turb.N2_c(node, k);      // Brunt-Väisälä frequency 

      // Galperin's clipping
      if (N2 < 0.0) {
         const double upper = sqrt(-0.56*turb.tke[k]/N2);
         turb.mxl[k] = min(turb.mxl[k], upper);
      }   



      // Max. mixing length based on dissipation; mxlmin prevails
      const double mxlmax_dissip = pow<3>(cmiu0*sqrt(turb.tke[k]))/turb.epsmin();

      // Combined max. mixing length including geometric limit
      const double mxlmax = min(turb.maxMixingLength(node, k), mxlmax_dissip);

      // Clamp the mixing length between the minimum and maximum values
      turb.mxl[k] = clamp(turb.mxl[k], turb.mxlmin(depth), mxlmax);

      assert(turb.tke[k] >= 0 && "Negative TKE");


   } // for k


   // Extrapolate q2, xl to bottom mainly for diffusivities
   turb.tke[kb] = turb.tke[kb + 1];
   turb.mxl[kb] = turb.mxl[kb + 1];


   // Compute vertical diffusivities at new time
   turb.computeDiffusivities(node);

   // make all the variables uniform below the bottom level kb
   for (int k = 0; k < kb; k++) {
      node->dfv[k] = node->dfv[kb];
      node->dfh[k] = node->dfh[kb];
      turb.tke[k] = turb.tke[kb];
      turb.mxl[k] = turb.mxl[kb];
      turb.nu_tke[k] = turb.nu_tke[kb];
      turb.nu_phi[k] = turb.nu_phi[kb];
   }

      

}



extern "C" __global__ void computeTurbulence(void) {

   NODE(node);

   // Calls the templated function to compute the turbulence model parameters.
   // turbulenceModel is just a class enum version of itur.
   computeTurbulenceModel<turbulenceModel>(node);

}



template<TurbulenceModel M>
__device__ __forceinline__ double getTKE(const Turbulence<M> &turb, int k) {
   if constexpr (M == TurbulenceModel::GLS)
      return turb.tke[k];
   else
      return 0.0;
}
template<TurbulenceModel M>
__device__ __forceinline__ double getMXL(const Turbulence<M> &turb, int k) {
   if constexpr (M == TurbulenceModel::GLS)
      return turb.mxl[k];
   else
      return 0.0;
}
