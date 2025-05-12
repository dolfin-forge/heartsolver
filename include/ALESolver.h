#include <fstream>
#include <map>
#include <ufc.h>
#include <cmath>
#include <lapack.h>

#include <dolfin/fem/UFC.h>
#include <dolfin/fem/Form.h>
#include <dolfin/mesh/MeshFunction.h>
#include <dolfin/mesh/BoundaryMesh.h>

#include <NodeNormal.h>
#include <ErrorEstimate.h>
#include <TimeDependentPDE.h>
#include <ElasticSmoother.h>
#include <LaplacianSmoother.h>

#include "Mesh_Deformer.h"
#include "MBC_Function.h"
#include "heart.h"
#include "InflowProfile.h"

#include <fstream>
#include <iostream>

#ifndef __ALE_SOLVER_
#define __ALE_SOLVER_

namespace dolfin { 
  namespace unicorn {

    class ALESolver : public TimeDependentPDE
    {
      public:
        ALESolver(
            Mesh& mesh,
            Function& velocity,
            Function& initial_velocity,
            Array <BoundaryCondition*>& bc_mom,
            Array <BoundaryCondition*>& bc_con,
            Function& body_force,
            real viscosity,
            real shear_modulus,
            real density_f,
            real density_s,
            real K_inv,
            real total_time,
            real time_step_size,
            Mesh_Deformer& mesh_deformer,
            MBC_Function& bcf_mom_wall,
            MBC_Function& bcf_mom_in,
            BoundaryMesh& boundary_mesh,
            dolfin::uint& fix_point,
            dolfin::uint& fix_point_core,
            Function& boolbc,
            MeshFunction<bool>& solid_cells,
            MeshFunction<bool>& solid_vertices,
            Function& solidvertices,
            MeshFunction<bool>& pororus_cells,
            Function& porousvertices,
            MeshFunction<bool>& papillary_cells,
            MeshFunction<bool>& papillary_vertices,
            Function& papillaryvertices,
            Function& testsurface,
            real* centrum,
            Checkpoint& chkp,
            real& mass_flow_rate,
            MeshFunction<dolfin::uint>& sub_domains_facets,
            dolfin::uint& mitral_point,
            dolfin::uint& mitral_point_core,
            real& phi,    // Inflow angle
            real& theta,  // Inflow angle
            InflowProfile& inflow_profile);
        ~ALESolver();

        int sample;
        int stepping;
        int phase;
        Mesh mesh_copy;
        real total_volume_ale;

        std::vector<real> obs_pos, obs_velo, space_shift, new_obs_pos, n_core,n_core_inflow;
        //Smoothing the mesh with ElasticSmoother and LaplacianSmoother
        void smoothMesh(bool adaptive);
        //Deforming the mesh according LaplacianSmoother
        void deform(Function& X);
        //Deforming the solid part of the mesh with the changes in X
        void deform_solid(Function& X);
        // Copy mesh coordinates into X array/function
        void computeX(Function& X);

      protected:
        //Computing the inverse of volume
//        void ComputeVolInv(Mesh&, Function&);
        void preparestep();
        void prepareiteration();
        void save(Function&, real);
        virtual void setParameters();
        //Calculating hmin
        void GetMinimumCellSize(Mesh&, real&);
        //Defining the dofs map according the forms
        void definedofs(Form& );
        //Computing alpha for marking the domains for different boundary conditions
        void computeAlpha(MeshFunction<dolfin::uint>& );
        //Computing the time derivative
        void ComputeTimeDerivative(Mesh& mesh, Function& w, Function& w0, real k, Function& dtw);
        //Saving the coordinates for communicatin in parallel
        void savecoordinates(Mesh& , std::vector<Function*>&);
        //Checking if a core contains the outflow domain
        void containsoutflow(Mesh&, bool& , real*, uint&, real&);
        // Center of mass of the triangles marked as inflow triangles
        void computeInflowCenter(real inflow_center[3]);
        // Initialize functions that have different values for different subdomains, e.g. density in fluid and solid part
        void init_subdomain_function(MeshFunction<bool>& cell_marker, Function& property_function, real true_value, real false_value);

        Array <BoundaryCondition*>& bc_mom;
        Array <BoundaryCondition*>& bc_con;
        Function& U; // fluid velocity
        Function W; // mesh velocity
        Function phi_solid;   // Phase function for solid subdomain. 1 in fluid, 0 in solid
        Function mu;          // Dynamic viscosity (fluid)/shear modulus (solid)
        Function rho;         // Density
        Function alebool;     // True for surface, false for internal vertices
        Function solidvertices; // 1 in solid, 0 in fluid. Not sure why this isn't just phi_solid inverted, but they seem to work differently
        
        Function fs; //change in distance between papillary muscle and leaflet from resting distance
        Function distance; //Distance between papillary muscle and leaflet
        Function kSpringf;
        real kSpring = 2.0; // Spring constant
	Function direction;

        MeshFunction<bool>& solid_cells;
        MeshFunction<bool> masked_vertices;

        uint nsd, local_dim; 
        real total_area;

        real mu_f;            // Dynamic viscosity
        real mu_s;            // Shear modulus
        real rho_f;           // Fluid density
        real rho_s;           // Solid density

      private:
        //Computing the incremental change of X used to deform the solid
        void computeXinc();
        //Computing the mesh velocity
        void computeW();
        //Computing the pressure
        void computeP();
        //Computing the stress tensor
        void computeS();
        //Computing the inverse of the volume, used for computing stress tensor
        void ComputeVolInv();
        //Computing the quality of each cell and printing to separate vtu files for debugging
        void ComputeCellQuality(bool print_to_file = false);
        //Computing the triple decomposition
        void computeTripleDecomposition();
        void tripleDecomposition(real*& grad_u, real* shear, real* strain, real* rotation);
        //Shifting the function for time stepping
        void shift();
        void u0();
        //Computing the stabilization
        void computeStabilization(Mesh& mesh, Function& w, Function& wmesh, 
            real k, Vector& d1vector, Vector& d2vector, Vector& d3vector);
        //Computing the mean of a function
        void computeMean(Mesh&, Function&, Function&);
        //Shifting the velocity for calculating the relative velocity
        void positionshift(Function& , Function&, std::vector<real>&);
        
        // Computes the distances between poits in solid parts (leaflets)
        void computeDistances();

	// Sets fixed points from which to check distances from file
	void getPapillaryPoints();

        // computes forces
	void computeForces();

        void computeRestingDistance();


//        real mu_f;            // Dynamic viscosity
//        real mu_s;            // Shear modulus
//        real rho_f;           // Fluid density
//        real rho_s;           // Solid density
        real Presnorm;

        Function P;           // pressure
        Function alpha;
        Function Um;          // Velocity mean, Um=(U-U0)/2
        Function Wm;          // Mesh veolcity mean, Wm=(W-W0)/2
        Function Fake;
        Function U0;          // Velocity from last time step
        Function W0;          // Mesh velocity from last time step
        Function d3;          // Stabilization parameter
        Function d1;          // Stabilization parameter
        Function d2;          // Stabilization parameter
        Function* kf;         // Time step (f is for function)
        Function normal_ale;  // Normal vector to heart boundary
//        Function mu;          // Dynamic viscosity (fluid)/shear modulus (solid)
//        Function rho;         // Density
        Function K_invf;      // Inverse of permeability of porous part
        Function U_eval;
        Function U_eval_mean;
        Function Xtmp;
        Function Xtmp2;
        Function Xinc;
        Function X0;
        Function X;
        Function dtu;         // Time derivative of velocity
        Function alesurface;
//        Function alebool;     // True for surface, false for internal vertices
        Function Ela;
        Function phi_porous;  // Phase function for porous subdomain
        Function S;           // Stress tensor
        Function S0;          // Stress tensor from the last time step
        Function Sdot;        // Time derivative of stress tensor. Fluid equation is solved for velocity, so solid must also be for velocity rather than displacement.
        Function Sdot0;       // Time derivative of stress tensor from last time step
        Function vol_inv;     // Inverse of cell volume. When iterating over cells, multiply with this to cancel scaling by volume
        Function cell_qual_global; // Stores the cell quality to print it to file
        Function gradU;       // The gradient of the velocity field. Used for triple decomposition
        Function triple_shear;// Shear component from the triple decomposition
        Function triple_strain; // Strain component from the triple decomposition
        Function triple_rotation; // Rotation component from the triple decomposition

        Vector boolvec;
        Vector surfacevec;
        Vector X0x, Xx, Xincx;
        Vector U0x, W0x, dtux;
        Vector Px;
        Vector Wx;
        Vector Wmx;
        Vector Umx;
        Vector d1x;
        Vector d2x;
        Vector d3x;
        Vector kfx;
        Vector normalx;
        Vector mux;
        Vector rhox;
        Vector indicatorx;
        Vector Xtmpx, Xtmp2x;
        Vector motionx;
        Vector ALEx, ALEmx;
        Vector Presidual;
        Vector Uevalmeanx,Uevalx;
        Vector Alphax;
        Vector Pb;
        Vector Elax;
        Vector phi_solidx;
        Vector phi_porousx;
        Vector Sx;
        Vector S0x;
        Vector Sdotx;
        Vector Sdot0x;
        Vector Stmp;
        Vector Sresidual;
        Vector gradUx;
        Vector triple_shearx;
        Vector triple_strainx;
        Vector triple_rotationx;
        Vector vol_invx;
        Vector cell_qual_globalx;

        Vector resting_distance; // Stores distance in first timestep
	Vector distancex;
      //  Vector f; // For storing forces
        Vector fsx; // Storing distance changes
        Vector directionx; // Storing direction of the force    
 
        Matrix PM;
        Matrix M;

        Form* a;
        Form* aC;
        Form* LC;
        Form* MeanP;
        Form* L;
        Form* aS;
        Form* LS;
        Form* aGrad;
        Form* LGrad;

        Form* LSpring; // For computing forces

        File pfile;
        File afile;
        std::ofstream VariableFile;
        std::ofstream UapexFile;			
        std::ofstream UoutflowFile;		
        std::ofstream UinflowFile;		
        std::ofstream forceFile;
        std::ofstream pressure_volume_File;
        std::ofstream mean_pressure_volume_File;
        std::ofstream energyFile;
        std::ofstream workFile;
        std::ofstream ofile;
        std::vector<std::pair<Function*, std::string> > output; // velocity and pressure

        MeshFunction<int> cell_b_marker;
        MeshFunction<int> cell_marker;
        MeshFunction<real> alpha_marker;
        MeshFunction<real> h0;
        MeshQuality qual;
        MeshFunction<bool> smoothed_cells;
        ElasticSmoother* smoother;
        LaplacianSmoother* lsmoother;
        MeshQuality* mqual;
//        MeshFunction<bool> masked_vertices;
        int smooth_counter;
        real mu_bar;

        NodeNormal node_normal;
        Mesh_Deformer& mesh_deformer;
        Checkpoint& chkp;
        std::map<dolfin::uint, std::vector<dolfin::uint> > send_ghost;
        std::vector<Function*> testmesh;
        std::vector<Function *>func;
        std::vector<Vector *> vec;
        std::vector<Vector*> testvec;

        MeshFunction<bool> original_solid_cells;
        MeshFunction<bool>& solid_vertices;
        MeshFunction<bool>& porous_cells;
        MeshFunction<bool>& papillary_vertices;

        double volume_pressure;
        double time_since_cycle_start;
        uint *indices, *c_indices;  
        uint fix_point; // id of apex
        uint fix_point_core; // id of PE owning the fix_point
        uint mitral_point;
        uint mitral_point_core;

        int root;
        uint  outflowindex;
        uint core_normal;
        uint normal_index;
        bool has_outflow;
        int numberofcores;
        int savecounter;
        int total_counter; 
        real cen[DIM];
        real old_volume;
        real total_Entry; 
        real* mass_flow_rate;
        real* phi; 
        real* theta;
        MeshFunction<dolfin::uint> sub_domains_facets_ale;
        real area;
        real qual_min;
        int no_samples;
        bool check_restart;
        real total_outflow;
        real total_outflow_parallel;
        real Mean_parallel;
        real Max_parallel;
        real cfl; 
        real tolerance;

        Point leftPapillaryPoint;
	Point rightPapillaryPoint;
//        uint left_papillary_muscle_index= 235000;
//	uint right_papillary_muscle_index = 235000;

//        std::ofstream distance_file_left;
 //       std:: ofstream distance_file_right;

 
    }; // class ALESolver
  } // namespace unicorn
} // namespace dolfin
#endif
