/* 

Copyright 1996-2006 Roeland Merks

This file is part of Tissue Simulation Toolkit.

Tissue Simulation Toolkit is free software; you can redistribute
it and/or modify it under the terms of the GNU General Public
License as published by the Free Software Foundation; either
version 2 of the License, or (at your option) any later version.

Tissue Simulation Toolkit is distributed in the hope that it will
be useful, but WITHOUT ANY WARRANTY; without even the implied
warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with Tissue Simulation Toolkit; if not, write to the Free
Software Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA
02110-1301 USA

*/

// mainpage.h contains no C++ code, it is for the main page of the
// documentation
#include "mainpage.h"

/*! Implementation of the Glazier & Graner cellular Potts model **/
#ifndef _CA_HH_
#define _CA_HH_
#include <vector>
#include <stdio.h>
#include "graph.h"
//#include "dish.h"
#include "cell.h"
#include <array>
#include <map>
#include <set>

class Dish;



struct ClusterStats {
    int num_clusters = 0;               // Total A + B clusters
    int num_isolated_cells = 0;         // Clusters with M == 1 cell
    double isolated_cell_frac = 0.0;    // Fraction of all cells in M == 1 clusters
    double largest_cluster_frac = 0.0;  // Fraction of all cells in largest cluster
    bool has_percolating_cluster = false;
    double mean_circularity = 0.0;      // Mean 4*pi*A / P_geom^2 for M >= 2 clusters
    double weight_avg_mass = 0.0;       // <M^2> / <M> (in cells)

    // Saved for MeasureClusterDiffusion (indexed by cell ID and cluster ID)
    std::vector<int> cell_cluster_id;   // -1 if invalid/dead
    std::vector<int> cluster_mass;      // Number of cells in each cluster
    std::vector<std::vector<int>> cluster_cells; // Member cell IDs per cluster
};

struct CellDynamicsState {
    std::vector<double> x_cm;
    std::vector<double> y_cm;
    std::vector<bool> valid;
    std::vector<bool> is_interface;
    std::vector<std::vector<int>> neighbors; // Sorted unique neighboring cell IDs
};

struct CellDynamicsMetrics {
    double msd_bulk = 0.0;
    double msd_interface = 0.0;
    double t1_swap_frac_bulk = 0.0;      // Fraction of bulk cells gaining >= 2 new neighbors
    double t1_swap_frac_interface = 0.0; // Fraction of interface cells gaining >= 2 new neighbors
    // Unwrapped single-cell displacements since prev state (used by MeasureClusterDiffusion)
    std::vector<double> dx;
    std::vector<double> dy;
};

struct ClusterDiffusionBin {
    int count = 0;
    double mean_Rcm_sq = 0.0;   // <|Delta R_CM|^2> over lag dt
    double mean_coop = 0.0;     // M * |Delta R_CM|^2 / mean(|Delta r_i|^2)
};


class Dir {
  
  /* To store a celldirection matrix */
  friend class CellularPotts;
public:

  Dir() {
    aa1=0.; aa2=0.;
    bb1=0.; bb2=0.;
    lb1=0.; lb2=0.;
  }

  double  aa1,aa2;
  double  bb1,bb2;
  double  lb1,lb2;
};

class CellularPotts {

  friend class Info;
  friend class Morphometry;
    
public:
  //! \brief Constructs a CA field. This should be done in "Dish".
  CellularPotts(std::vector<Cell> *cells, const int sizex=200, 
		const int sizey=200 );
  // empty constructor
  // (necessary for derivation)
  CellularPotts(void);


  /*! \brief Stretched induced cell growth and division.
    
  See Hogeweg (2000), Journal of Theoretical Biology.

  Find stretched cells, and increase their target area.
  Find enlarged cells, and divide them.*/
  void CellGrowthAndDivision(int time);

  /// program first divisions for MFs
  void Programmed_Division(void);

  void Programmed_Division(bool phase);

  // get the approx middle of a cell
  vector<int> MiddleOfCell(int sig);

  // called by Programmed_Division() to set maternal factors
  void set_MF(vector<vector<int>> middles, int gene, double conc=1., double conc2=0., bool mod_second = false);

  vector<bool> divide_vector(void);

  int CountCells(void) const;  

  int CountSomaticCells(void); 

  void start_network(vector<vector<int>> start_matrix, vector<bool> start_pol={0,0,0,0});

  void update_network(int tsteps);

  void update_phase_network(int tsteps);

  double numeric_step(vector<double>& gene_list, double conc, int gene_n, int tsteps);

  void add_noise();

  void noise_term(double &x);

  void randomise_network(void);

  void print_random_cell(void);

  pair<int,int> GetTargetandVolume();

  bool CycleCheck();

  void set_long_switches(map<pair<int,int>,int>& tally);



  void PrintColourList();


  void SetAllStates();

  int get_ntypes(void);

  void set_num(int in);

  void set_seed(void);

  int hamming_distance(vector<bool> &str1, vector<bool> &str2);

  void CellHammingDifferences();

  void set_datafile(string file);


  // fitness methods. 
  void som_fitness(void);
  void update_fitness(void);
  void TypeFitness(void);

  int TypeFitness2(void);

  double get_fitness(void);


  void record_GRN(void); // record concentrations. 

  void print_cell_GRN(); // print concentrations of a cell. 

  // void RecordTypes();

  // void RecordAdultTypes();

  // unlikely to use, Dom has programmed for fun.
  void morphogenWave(void);

  void decay_morph(double& morph);

  void colourbymorph(void);

  void get_center(double* center);



  double BresenhamForCircle(int x1, int y1, int x2, int y2, int dx, int dy, int decide, double *center, double rad);

  double CircleNegGrad(double m, double *center, double rad);

  double CirclePosGrad(double m, double *center, double rad);
  

  double WhiteSpace();

  void EarlyWhiteSpace();


  double BresenhamLine(int x1, int y1, int x2, int y2, int dx, int dy, int decide, int m_contig);

  double neg_grad(double m, int m_contig);

  double pos_grad(double m, int m_contig);

  void plotPixel(int x1, int y1, int x2, int y2, int dx, int dy, int decide);


  void cell_concentrations();

  void cell_divisions();

  void phenotype_time();

  map<int, int> get_phenotype_time();

  map<int, int> get_AdultTypes();


  unordered_map<string, int> transitions(bool cycling);
  
  void set_switches(map<pair<int,int>,int>& tally);


  bool SoloCheck();

  void UpdateTheta();

  double get_enzyme_conc(int n, int x, int y);

  bool CheckAllConnected(double threshold=1.);

  bool RemoveUnconnectedCells(int max_cells = 10);

  double VecDoubleDeriv(vector<double>& vex);

  void ShapeFitness();

  // void InitShape(int n);

  // void AddNewShape();
  
  // double ChangeInShape();

  double Curvature();

  bool CheckShape();

  double AngleCurvature();

  void SetCellCenters();

  void StartSheetTypes();

  void RandomSheetType();

  vector<int> CellsFromCAC(vector<array<int,2>> cac);

  void DrawPerimeter(Graphics *g, vector<int> pcells);

  vector<array<int,2>> PerimeterCAC();

  void DrawListofCAC(Graphics *g, vector<array<int,2>> cac);

  int PerimeterFitness();

  long TotalArea();

  vector<int> LinkPerimeter();

  void PerimeterGrid();

  vector<vector<int>> CellNeighbours(vector<int> cell_list); 

  void update_cell_velocities_MCS();

  void CellExposure();

  vector<vector<bool>> ReturnGridBad();
  int** ReturnGrid();

  inline bool MaintainedShape()
  {
    return ShapeMaintained;
  }

  void PrintPhenotypes();

  void PrintColours();

  void SetColours();

  void DestroyCellsByPhenotype(int type, bool save=true, int type2=-2, int type3=-2, int type4=-2);

  void DestroyCellsByMorphogen(int morph, double conc=0.5);

  void DestroyCellsByRadius(double rad);


  void IntroduceMorphogen(int num);

  // true = divide down vertical axis, false = divide across horizontal axis
  void xyCellDivision(int id, bool direction, int t=0);

  int VerticalLine(int id);

  int HorizontalLine(int id);



  double AverageBinding();

  void BindingBetweenCells();

  void RecordGamma();

  void OutputGamma();

  double AvgMedsOn();

  void DeviationCheck();

  double CompareGrid(int **grid2);

  void swap_cells(void);

  int random_cell(void);

  void CountTypesTime(void);

  void PrintTypesTime(bool prune=false);

  void RecordMasses(bool phase_only=false);

  void CellVelocities();

  void SpecialVelocity();

  void Directionality();

  vector<pair<double, double>> scc_momenta(vector<vector<int>> sccs);


  vector<pair<double, double>> scc_polar_momenta(vector<vector<int>> sccs);

  pair<double, double> momenta(void);

  void diff_anisotropy(vector<vector<int>> sccs);

  void division_anisotropy(vector<vector<int>> sccs);

  void OutputInitConcs();

  void SingleCellDirection();

  void RecordSizes();

  void OutputSizes();

  void CheckCellsInBud();

  void ColourIndex();

  void PrintHexColours();

  void ColourCells();

  void ColourCells(bool phase);

  void FillGrid();

  void FractureSheet();

  void FractureSheet(int n_cells);

  // make whole grid voronoi cell tesselatoin
  void Voronoi();
  
  //specify rectangular area of voronoi tesselation
  void Voronoi(int xlen, int ylen, int shift=0, int xshift=0, bool turnonphase=false);

  void VoronoiSeparated(int xlen, int ylen, int shift, int xshift, bool turnonphase=false);

  void ToppingVoronoi();

  int ReturnHeight();

  void DrawDisplacement(Graphics *g);

  void MeanSquareDisplacement();

  double SumEnergy();

  void SetMediumArea();

  bool IsLocallyConnected(int* nbs, int check_val);


  vector<vector<double>> ReturnMSD();

  vector<double> ReturnDriftCorrectedMSD();

  void ShapeIndex();

  void removeVolume(int i, int j, int celln);

  void addVolume(int i, int j, int celln);



  void ShapeIndexByState();

  void PhaseShapeIndex(int time=0, bool measure_proportion=false);

  void MeasureShapeIndex();

  void AverageShapeIndex();

  vector<double>& ReturnShapeIndex();

  void MeasureHexaticOrder();

  void AverageHexaticOrder();

  vector<double>& ReturnHexaticOrder();



  vector<double> GetVolumes();

  vector<double> measureAnisotropy();

  void initVolume();

  map<int,vector<double>> Get_state_shape_index();

  vector<double> TrueAdhesion();

  void AdhesionByState();

  map<int,vector<double>> Get_state_Adhesion();

  vector<double> PerimitersRadiusN(double radius=sqrt(13), double correction=36.);

  void Init_Optimizer();

  double Optimizer();

  bool EndOptimizer(int time);


  pair<double,double> LengthWidth(bool do_coeff);

  void ConstrainedGrowthAndDivision(int time);

  void DiscreteGrowthAndDivision(int time);


  pair<double,double> ShapeAlignmentByPhase();

  pair<double,double> PhaseZValues();

  // void TypeGrowDivide(bool state, vector<bool> &which_cells);

  // void TypeGrowDivideDistribution(vector<int> &to_increase);

  void VolumeAddition();

  void SetXTip();

  void ColourCellsByShape();

  void ColourCellsByIndex();

  void PhaseHexaticOrder(int time=0);

  void HexaticOrder(int time=0);

  void ShapeOrder(int time=0);

  vector<double> GetHexes();

  map<int,vector<double>> GetHexaticOrderList();

  map<int, vector<pair<int,double>>> Get_time_hexatic_order();

  map<int, vector<pair<int,double>>> Get_time_shape_index();

  vector<pair<int,double>> Get_sheet_hexatic_order();

  vector<pair<int,double>> Get_sheet_shape_index();

  bool SpawnCell(int x, int y, int cp_sigma, int time);

  int FindHighestCell();

  double von_mises_random(double mean, double kappa); 

  pair<int,int> ChooseAddPoint(int max_point=par.sizey);

  pair<int,int> ChooseAddPointtoTop(int max_point=par.sizey);

  int CheckAddPoints();

  int TopStalk();

  void SetAreas(int area);

  void SetLengths(int tlength);

  void PrintLengths();

  int EmptySpace();

  double Cooperativity(int time_skip=1);

  int GetNewPerimeterIfXYWereAdded(int sxyp, int x, int y, const int* neighbor_spins);

  int GetNewPerimeterIfXYWereRemoved(int sxy, int x, int y, const int* neighbor_spins);

  void MeasureCellPerimeters();

  void MeasureSinglePerimeter(int targetsigma);


  void SetPerims(int tperim);

  void WetTopCells(int width, int depth);

  void WetAbove(int width, int depth);

  void WetAllCells();

  double HTouchMedium();
  
  void StartWettingNetwork();

  int WettingLength();

  bool WettingDepinned();

  void WetRandomCells();

  int init_wet_length;
  double WettingRatio();

  int ContactAngle();

  int EpiContactAngle();


  double GetContactAngles();
  vector<double> tmp_angles;

  double NeighbourExchangeRate();

  double ReturnShapeProportion();

  void AddEpithelialLayer();

  int CountEpithelial();

  int MediumExchangeRate();

  double avgMedMovement();

  double MedPSuccessRate();

  void ApoptoseDeadCells();

  vector<double> HydrostaticPressure();

  void RecordPressure();

  void RecordStress();

  void CheckIfCellTouchingMedium();

  map<int, bool> ReturnMediumTouching();

  vector<double> AdhesionStress();

  vector<vector<int>> t1transitions();

  vector<vector<double>> find_shared_centres();

  void PopulateSparseCells(double density, double R, int shiftx, int shifty);

  /* SYNTHETIC MULTICELLULAR STRUCTURE METHODS */
  void SyntheticNetwork();

  void StartSyntheticNetwork(int start_point=0);

  void StartSyntheticNetwork(Cell &newcell);

  // this is going to be quite costly and iterate over the whole grid so we should be 
  // efficien and try and double things up.
  void SurfaceBindings();

  void OutputSyntheticNetwork(int thetime);

  void SyntheticGrowth();

  void UpdateSyntheticCellConstraints();

  void MakeSpheroid(int centerx, int centery, int radius);

  void DivideCellsNoGrid(vector<bool> which_cells);

  void ClearGrid();

  double MeasureDomainSizeR(vector<double>* out_C_r = nullptr);

  // dynamic adhesion project methods
  void UpdateDynamicAdhesion();

  void StartDynamicAdhesion();

  void AddtoMeeting(int i, int j);
  void SnapMeeting(int i, int j);
  int GetMeeting(int i, int j);


  inline double GetDynamicAdhesion(int i, int j) const
  {
    return DynamicAdhesions[i][j];
    // int row = std::max(i, j);
    // int col = std::min(i, j);
    // return DynamicAdhesions[(row * (row + 1) >> 1) + col];
  }

  inline double DynamicAdhesionDiff(int i, int j) const
  {
    // if (i==j)
    //   return 0;
    // else if (i == 0)
    //   return par.dynJmed;
    // else if (j == 0)
    //   return par.dynJmed;
    if (i != j)
    {
      return par.Jdyndiff;
    }
    else if (i==0)
    {
      return par.AstaticJ;
      // cout << "return 2: " << GetDynamicAdhesion(i, j) << endl;
      // return GetDynamicAdhesion(i, j);
    }
    else
    {
      return par.BstaticJ;
    }
  }

  void SetSortingTypesRandomly();

  double CalculateABBoundaryLength();





  // inline double prop_success()
  // {
  //   // cout << "Successes: " << flip_true << "  Fails: " << flip_false << endl;
  //   double val = double(flip_true) / double(flip_true + flip_false);
  //   cout << "percent: " << val << "  average dH: " << dH_tally / double(flip_true + flip_false) << "  average neg dH: " << dH_neg / double(flip_true) << endl;
    
  //   return val;
  // }


  void ConstructSheet(int x, int y);

  // returns colour at this site
  int SiteColour(int x, int y);

  vector<vector<double>> OrganismGenes(int start);

  vector<int> OrganismTypes(int start);

  void Vectorfield();

  //Output norm on cell proteins for all cells. 
  void OutputProteinNorms();



  // personal random numbers for xoshiro RNG (each grid has its own state)
  uint64_t s_val[4]{1,1,1,1};

  // Keyword virtual means, that derived classed (cppvmCellularPotts) can override
  // this function and carry out the memory allocation in their preferred way
  // Every time AllocateSigma is called in the base class methods
  // the function belonging the actual type will be called
  virtual void AllocateSigma(int sx, int sy);
  
  // destructor must also be virtual
  virtual ~CellularPotts();

  /*! \brief Plots the dish to the screen or to a movie and searches the
   neighbours. 

   These distinct tasks have been lumped together in the
   same method because both for drawing the black lines between the
   cells and for searching the neighbours the cell borders have to be
   determined. */
  int **SearchNandPlot(Graphics *g=0, bool get_neighbours=true);

  int **GetNeighbourArray();

  vector<vector<int>> SearchNforVertices();

  vector<pair<int,int>> SearchNforEdges();
  

  //! Plot the dish to Graphics window g
  inline void Plot(Graphics *g) {
    SearchNandPlot(g, false);
  }
  
  //! Searches the cells' neighbors without plotting
  inline int **SearchNeighbours(void) {
    return SearchNandPlot(0, true);
  }

  //! Return the total area occupied by the cells
  inline int Mass(void) {
    int mass=0;
    for (int i=0;i<sizex*sizey;i++) {
      if (sigma[0][i]>0) mass++;
    }
    return mass;
  }

  inline void Set_J(double J)
  {
    internal_J = J;
  }

  inline void set_mixJ(double mixJ)
  {
    internal_mixJ=mixJ;
  }

  inline void Set_evoJ(double J)
  {
    evo_J = J;
  }

  /*! Plot the cells according to their cell identity, not their type.
    
  The black lines are omitted.
  */
  void PlotSigma(Graphics *g, int mag=2);

  
  //! Divide all cells.
    void DivideCells(void) {
	  std::vector<bool> tmp;
    DivideCells(tmp);
  }
  
    /*! Divide all cells marked "true" in which_cells.
      
    \param which_cells is a vector<bool> with the same number of
    elements as the number of cells. It is a mask indicating which
    cells should be divided; each cell marked true will be divided.
      
     If which_cells is empty, this method divides all cells.
    */
    void DivideCells(std::vector<bool> which_cells, int t=0);
    
    /*! Implements the core CPM algorithm. Carries out one MCS.
      \return Total energy change during MCS.
    */
    int AmoebaeMove(long tsteps);

    int AmoebaeMoveLegacy(long tsteps);
  
    /*! \brief Read initial cell shape from XPM file.
      Reads the initial cell shape from an 
      include xpm picture called "ZYGXPM(ZYGOTE)",
      and it allocates enough cells for it to the Dish */
    // void ReadZygotePicture(void);

    
    // int BlobCounting(void); (not implemented?)
    
    // Used internally to assign a Cell object to each "blob"
    // "blobs" should already have different indices.
    //
    // (i.e. to start from a binary image you'd probably first want
    // to apply a blob counting algorithm
    void ConstructInitCells(Dish &beast);
    
    //! Returns the number of completed Monte Carlo steps.
    inline int Time() const {
      return thetime;
    }
  

    // not currently used? In Critter implementation (see Hogeweg
    // 2000) this was used to have cells divide at double their original area.
  inline int ZygoteArea() const {
    return zygote_area;
  }

  //! \brief Return the horizontal size of the CA plane.
  inline int SizeX() const {
    return sizex;
  }
  
  //! \brief Return the vertical size of the CA plane.
  inline int SizeY() const {
    return sizey;
  }
  
  /*! \brief Return the value of lattice site (x,y).

  i.e. This will return the index of the cell which occupies site (x,y). */
  inline int Sigma(const int x, const int y) const {
    return sigma[x][y];
  }
  
  // Was used to make it possible to enlarge the Graphics window in
  // X11 and replace the contents interactively. Not currently supported.
  void Replace(Graphics *g);

  /*! In this method the principal axes of the cells are computed using
   the method described in "Biometry", box 15.5 
   \return a pointer to a "new[]"ed array containing the directions.
   The memory has to be freed afterwards using the delete[] operator
  */
  Dir *FindCellDirections(void) const;

  /*! \brief Initialize the CA plane with n circular cells fitting in
    a cellsize^2 square.*/
  int ThrowInCells(int n, int cellsize);

  /*! \brief Initialize the CA plane with n cells using an Eden growth algorithm.

  \param n: Number of cells.
  \param cellsize: Number of Eden growth iterations.
  \param subfield: Defines a centered frame of size (size/subfield)^2 in which all cell will be positioned. 
  \return Index of last cell inserted.
  */
  int GrowInCells(int n_cells, int cellsize, double subfield=1.);
  int GrowInCells(int n_cells, int cell_size, int sx, int sy, int offset_x, int offset_y);
  
  //! \brief Adds a new Cell and returns a reference to it.
  inline Cell &AddCell(Dish &beast) {
    cell->push_back(Cell(beast));
    return cell->back();
  }
  /*! \brief Display the division planes returned by FindCellDirections.
    
  \param g: Graphics window
  \param celldir: cell axes as returned by FindCellDirections.
  */
  void ShowDirections(Graphics &g, const Dir *celldir) const;
  
  //! \brief Returns the mean area of the cells. 
  double MeanCellArea(void) const;

  double MeanCellPerimeter(void) const;
  
  /*! \brief Returns the cell density.

  Cell density is defined as the area occupied by cells divided by the size of the field.
  */
  double CellDensity(void) const; 
  
  //! \brief Set target lengths of all cells to the value given in parameter file.
  void ResetTargetLengths(void);
 
  int spins_converted;
  
  /*! \brief Give each cell a random cell type.
    
  The number of cell types is defined by the J parameter file. (See
  Jtable in parameter file).
  */
  void SetRandomTypes(void);

  /*! Cells grow until twice their original target_length, then
    divide, with rate "growth_rate"
  */
  void GrowAndDivideCells(int growth_rate);
  
  inline Cell &getCell(int c) {
    return (*cell)[c];
  }

  /*! Draw convex hull around all cells.
    \return The area of the convex hull in lattice sites.
  */
  double DrawConvexHull(Graphics *g, int color=1);
  
  /*! Calculate compactness (summed_area/hull_area) of all cells.
    This is a good measure for the density.
    \return Compactness.
  */
  double Compactness(double *res_compactness = 0, 
		     double *res_area = 0, 
		     double *res_cell_area = 0);
  
  void CopyProb(double T);

private:
  void IndexShuffle(void);
  // double DeltaH(int x,int y, int sxyp, int tsteps, PDE *PDEfield=0);
  double DeltaH(int x,int y, int sxyp, int tsteps, const int* neighbor_spins);
  bool Probability(int DH);
  void ConvertSpin(int x,int y,int kp);
  void ConvertSpinPerim(int x, int y, int kp, const int* neighbor_spins);
  void GetNeighborsSafe(int x, int y, int* nbs); 
  void SprayMedium(void);
  int CopyvProb(double DH,  double stiff);
  void FreezeAmoebae(void);
  void MeasureCellSizes(void);
  void MeasureCellSize(Cell &c);
  
  bool ConnectivityPreservedP(int x, int y);
  




  // little debugging function to print the site and its neighbourhood
  inline void PrintSite(int x,int y) {
	  std::cerr << "--------\n";
	  std::cerr << "[" << sigma[x-1][y-1] << " " << sigma[x][y-1] << " " << sigma[x+1][y-1] << "]\n";
	  std::cerr << "[" << sigma[x-1][y] << " " << sigma[x][y] << " " << sigma[x+1][y] << "]\n";
	  std::cerr << "[" << sigma[x-1][y+1] << " " << sigma[x][y+1] << " " << sigma[x+1][y+1] << "]\n";
  }

protected:
	void BaseInitialisation(std::vector<Cell> *cell);
  
protected:
  int **sigma;
  int sizex;
  int sizey;

  int **outside;

  int **old_nbhs;
  int old_cell_count{};

  vector<int> old_med_nbhs;
  bool exchange_encounter=false;

  vector<double> prev_x_med;
  vector<double> prev_y_med;
  vector<int> prev_sigmas;

  int medp_success=0;
  int medp_count=0;

  std::map<int, std::set< std::pair<int, int>>> cellVolumeList;
  map<int, int> vlist;
  std::map<int, std::set< std::pair<int, int>>> cellPerimeterList;


  

private:
  bool frozen;
  static const int nx[37], ny[37];
  static const int nbh_level[8];
  static int shuffleindex[9];
  std::vector<Cell> *cell;
  int zygote_area;
  int thetime;
  int n_nb;
  int n_nb_adh;
  int n_nb_perim;

  int stack[8]; // stack to count number of different surrounding cells, CHANGE TO MEMBER FUNCTION

  int init_colours=-20;

  double internal_T;

  double internal_J;

  double internal_mixJ;

  double evo_J;

  double tmp_hex_order;
  double transition_point;
  double tmp_avg_shape=0;

  double proportion_over_transition;
  int proportion_counter;

  int start_width;
  int opt_starty;

  double hexatic_tally{};
  double hexatic_counter{};
  vector<double> hex_vec{};

  double shape_tally{};
  double shape_counter{};
  vector<double> shape_vec{};

  int rows;
  int cols;






  // used for calculating the shane in shape over time in the lattice. 
  // int ***Shape;
  // int scount=0;
  bool ShapeMaintained=true;

  double leftover_mass_stem{};
  double leftover_mass_diff{};

  int** prev_nbs;
  vector<vector<double>> DynamicAdhesions;
  vector<int> DynamicMeeting;


  vector<map<int,int>> TypeCounts;


  // list of non-cycling cell types
  map<int,int> type_list;

  vector<vector<int>> matrix;
  vector<bool> polarity;
  int org_num=1;
  map<int,int> transition_cooldown_list;


  //count grid hits for awkward gradients
  long griditcount;

  int n_segments;

  long rad_count;

  bool early_contig;

  double previous_angle=0;
  double oldx=0;
  double oldy=0;
  double oldxcen=0;
  double oldycen=0;

  string data_file;




  long long accepted_flips_window = 0;
  long long attempted_flips_window = 0;
  double GetAndResetAcceptanceRatio() {
      if (attempted_flips_window == 0) return 0.0;
      double r = static_cast<double>(accepted_flips_window) / attempted_flips_window;
      accepted_flips_window = 0;
      attempted_flips_window = 0;
      return r;
  }

  ClusterStats MeasureClusterStats() const;
  CellDynamicsState CaptureCellDynamicsState() const;
  CellDynamicsMetrics MeasureCellDynamics(const CellDynamicsState& prev,
                                          const CellDynamicsState& curr) const;
  // Returns 5 bins: M in [2..4], [5..10], [11..25], [26..60], [61+]
  std::vector<ClusterDiffusionBin> MeasureClusterDiffusion(
      const ClusterStats& prev_c,
      const ClusterStats& curr_c,
      const CellDynamicsMetrics& cell_dyn) const;


};


#endif
