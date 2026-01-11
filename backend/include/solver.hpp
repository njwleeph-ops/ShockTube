#ifndef SOLVER_HPP
#define SOLVER_HPP

#include <vector>
#include <string>

#include <omp.h>


class ShockSolver {
public:
    // -----------------------------------------------------------------------------
    // Structures and Classes
    // -----------------------------------------------------------------------------

    /// Configuration
    struct Config {
        double length = 1.0;
        int num_cells = 1000;
        double gamma = 1.4;
        double CFL = 0.5;
        double end_time = 0.2;
    };

    /// Conservative Variables
    struct ConservativeVars {
        double rho;
        double rho_u;
        double E;
    };

    /// Primitive Variables
    struct PrimitiveVars {
        double rho;
        double u;
        double p;

        ConservativeVars to_conservative(double gamma) const;
    };

    /// Monte Carlo Data Structure.
    struct MonteCarloResults {
        std::vector<double> x;    // Grid position

        // Mean Values
        std::vector<double> mean_rho;
        std::vector<double> mean_u;
        std::vector<double> mean_p;
        std::vector<double> mean_entropy;

        // Standard deviations
        std::vector<double> std_rho;
        std::vector<double> std_u;
        std::vector<double> std_p;
        std::vector<double> std_entropy;

        // Confidence intervals 
        std::vector<double> ci95_lower_rho, ci95_upper_rho;
        std::vector<double> ci95_lower_u, ci95_upper_u;
        std::vector<double> ci95_lower_p, ci95_upper_p;
        std::vector<double> ci95_lower_entropy, ci95_upper_entropy;

        std::vector<double> analytical_rho, analytical_u, analytical_p, analytical_entropy;
        std::vector<double> sensor_x;

        int num_trials;     // Number of Monte Carlo samples
        double noise_level; // Gaussian noise std dev as fraction
        double computation_time_ms;
        bool success;      
    };

    /// Sensor Data Structure
    struct SensorReading {
        double position;
        double density;
        double velocity;
        double pressure;
        double entropy;
        double time;
    };

    /// Sparse Data Point Structure
    struct SparseDataPoint {
        double x;
        double rho;
        double u;
        double p;
    };

    /// Validation Data Structure
    struct ValidationMetrics {
        double L1_error_density;
        double L1_error_velocity;
        double L1_error_pressure;
        double L1_error_entropy;

        double L2_error_density;
        double L2_error_velocity;
        double L2_error_pressure;
        double L2_error_entropy;

        double Linf_error_density;
        double Linf_error_velocity;
        double Linf_error_pressure;
        double Linf_error_entropy;

        int num_points_validated;
    };

    /// Toro Test Cases
    enum class ToroTest {
        TEST1_SOD,
        TEST2_123,
        TEST3_BLAST_LEFT,
        TEST4_SLOW_SHOCK,
        TEST5_COLLISION
    };

    /// Time Integration Methods
    enum class TimeIntegration {
        RK2,      
        HANCOCK
    };

    // -----------------------------------------------------------------------------
    // Constructor
    // -----------------------------------------------------------------------------
    
    explicit ShockSolver(const Config& cfg);

    // -----------------------------------------------------------------------------
    // Initialization
    // -----------------------------------------------------------------------------

    /**
     * General Initialization
     * 
     * @param rho_L Density on left side [kg/m^3]
     * @param u_L Velocity on left side [m/s]
     * @param p_L Pressure on left side [Pa]
     * @param rho_R Density on right side [kg/m^3]
     * @param u_R Velocity on right side [m/s]
     * @param p_R Pressure on right side [Pa]
     * @param x_diaphragm Diaphragm location [m]
     * @param end_time End simulation time [s]
     */
    void initialize_shock_tube(double rho_L, double u_L, double p_L,
                               double rho_R, double u_R, double p_R,
                               double x_diaphragm = 0.5, double end_time = 0.25);

    /**
     * Initialize from Toro Test
     * 
     * @param test Toro Test choice
     */
    void initialize_toro_test(ToroTest test);

    /**
     * Initialize from sparse sensor data using Interp methods.
     *
     * Interpolation Methods:
     *   - "piecewise_constant": Detect discontinuity, average states per-side, apply step function.
     *   - "linear": Linear interpolation (smears discontinuities - not recommended for shocks).
     *   - "characteristic": Transform to characteristic variables before interpolating.
     *
     * @param sparse_data Sensor data
     * @param interpolation_method Interpolation method
     * @param diaphragm_x Diaphragm location
     */
    void initialize_from_sparse_data(const std::vector<SparseDataPoint> &sparse_data,
                                    const std::string &interpolation_method = "piecewise_constant",
                                    double diaphragm_x = -1.0);

    /**
     * Set sensor data to corresponding Toro Test.
     *
     * @param test Toro Test Class
     * @param sensor_positions Sensor positions to parse through
     * @return Sensor data according to each sensor position
     */
    static std::vector<SparseDataPoint> get_sensor_data_for_toro_test(
        ToroTest test,
        const std::vector<double> &sensor_positions);

    // -----------------------------------------------------------------------------
    // Setters
    // -----------------------------------------------------------------------------
    
    void set_flux(const std::string &flux_name);
     
    void set_time_integration(const std::string &method);
    
    // -----------------------------------------------------------------------------
    // Simulation Control
    // -----------------------------------------------------------------------------
    
    void step();

    void run();

    // -----------------------------------------------------------------------------
    // Sensor Operations
    // -----------------------------------------------------------------------------
    
    void place_sensors(const std::vector<double> &positions);

    std::vector<SensorReading> get_sensor_readings() const;

    /// Compute analytical solution at each sensor
    std::vector<SensorReading> get_analytical_at_sensors() const;

    // -----------------------------------------------------------------------------
    // Validation
    // -----------------------------------------------------------------------------

    /**
     * Analytical Solution Computation
     *
     * Based on Toro's "Riemann Solvers and Numerical Methods for Fluid Dynamics"
     * Chapter 4: The Riemann Problem for the Euler Equations.
     *
     * @param rho_exact Output density array [kg/m^3]
     * @param u_exact Output velocity array [m/s]
     * @param p_exact Output pressure array [Pa]
     * @param entropy_exact Output entropy array [J/K]
     */
    void compute_analytical_solution(std::vector<double> &rho_exact,
                                    std::vector<double> &u_exact,
                                    std::vector<double> &p_exact,
                                    std::vector<double> &entropy_exact) const;

    /**
     * Validate numerical solution against analytical solution
     *
     * Compute L1, L2, and Linf error norms:
     *     L1 (mean abs error): average error magnitude.
     *     L2 (RMS error): root-mean-square error.
     *     Linf (max error): worst-case pointwise error.
     *
     * @return Validation metric
     */
    ValidationMetrics validate_against_analytical() const;

    /**
     * Monte Carlo Uncertainty Propogation
     *
     * @return Monte Carlo data
     */
    MonteCarloResults run_monte_carlo_uncertainty(
        const std::vector<SparseDataPoint> &base_sensors, // Nominal sensor readings without noise
        double noise_level,                               // Guassian noise std dev as fraction
        int num_trials,                                   // Number of Monte Carlo samples
        const std::string &interpolation_method,          // linear or piecewise constant methods
        const std::string &time_integration_method        // Either RK2 for RK2 or Hancock for MUSCL-Hancock
    );

    // -----------------------------------------------------------------------------
    // Getters
    // -----------------------------------------------------------------------------
    
    const std::vector<double> &get_density() const { return rho_; }

    const std::vector<double> &get_velocity() const { return u_; }

    const std::vector<double> &get_pressure() const { return p_; }

    const std::vector<double> &get_positions() const { return x_; }

    std::vector<double> get_entropy() const;

    double get_current_time() const { return t_; }

    int get_step_count() const { return step_count_; }

    double get_total_mass() const;

    double get_total_energy() const;

    double get_entropy_generation() const;

private:
    // -----------------------------------------------------------------------------
    // Constants
    // -----------------------------------------------------------------------------
    static constexpr double TOL = 1e-10;
    static constexpr int MAX_ITER = 100;
    static constexpr int MAX_STEPS = 1000000;

    // -----------------------------------------------------------------------------
    // Member Variables
    // -----------------------------------------------------------------------------
    
    Config cfg_;
    double dx_;
    double t_;
    int step_count_;

    std::string flux_type_;
    TimeIntegration time_integration_;

    // Primitive variables
    std::vector<double> rho_;
    std::vector<double> u_;
    std::vector<double> p_;

    // Conservative variables
    std::vector<double> rho_u_;
    std::vector<double> E_;

    // Grid
    std::vector<double> x_;

    // Sensors
    std::vector<double> sensor_positions_;
    std::vector<int> sensor_indices_;

    // Initial conditions (for analytical solution)
    struct InitialConditions
    {
        double rho_L, u_L, p_L;
        double rho_R, u_R, p_R;
        double x_diaphragm;
        double end_time;
        bool is_valid;
    } initial_conditions_;

    // -----------------------------------------------------------------------------
    // Variable Conversions
    // -----------------------------------------------------------------------------
    
    void primitives_to_conservative();
        
    void conservatives_to_primitives();

    // -----------------------------------------------------------------------------
    // Timestep Computation
    // -----------------------------------------------------------------------------
    
    double compute_timestep() const;

    void step_RK2();
        
    void step_hancock();

    // -----------------------------------------------------------------------------
    // Flux Computation
    // -----------------------------------------------------------------------------
    
    /**
     * Entropy-Stable Flux
     *
     * @param rho_L Density on left side [kg/m^3]
     * @param u_L Velocity on left side [m/s]
     * @param p_L Pressure on left side [Pa]
     * @param rho_R Density on right side [kg/m^3]
     * @param u_R Velocity on right side [m/s]
     * @param p_R Pressure on right side [Pa]
     * @param F_rho Output flux array for density
     * @param F_rhou Output flux array for momentum
     * @param F_E Output flux array for Energy
     */
    void solve_entropy_conservative(double rho_L, double u_L, double p_L,
                                    double rho_R, double u_R, double p_R,
                                    double &F_rho, double &F_rhou, double &F_E);

    /**
     * Full entropy-stable flux computation
     *
     * @param rho_L Density on left side [kg/m^3]
     * @param u_L Velocity on left side [m/s]
     * @param p_L Pressure on left side [Pa]
     * @param rho_R Density on right side [kg/m^3]
     * @param u_R Velocity on right side [m/s]
     * @param p_R Pressure on right side [Pa]
     * @param F_rho Output flux array for density
     * @param F_rhou Output flux array for momentum
     * @param F_E Output flux array for Energy
     *
     * @see compute_dissipation()
     * @see solve_entropy_conservative()
     */
    void solve_entropy_stable(double rho_L, double u_L, double p_L,
                            double rho_R, double u_R, double p_R,
                            double &F_rho, double &F_rhou, double &F_E);

    /**
     * MUSCL - RK2 Spatial Reconstruction
     *
     * @param F_rho Output flux array for density
     * @param F_rhou Output flux array for momentum
     * @param F_E Output flux array for Energy
     * 
     * @see slope_limit()
     * @see solve_HLLC() || solve_entropy_stable() depending on flux_type_
     */
    void compute_fluxes_MUSCL(std::vector<double> &F_rho, std::vector<double> &F_rhou, std::vector<double> &F_E);
        
    /**
     * HLLC Riemann Solver
     *
     * @param rho_L Density on left side [kg/m^3]
     * @param u_L Velocity on left side [m/s]
     * @param p_L Pressure on left side [Pa]
     * @param rho_R Density on right side [kg/m^3]
     * @param u_R Velocity on right side [m/s]
     * @param p_R Pressure on right side [Pa]
     * @param F_rho Output flux array for density
     * @param F_rhou Output flux array for momentum
     * @param F_E Output flux array for Energy
     */
    void solve_HLLC(double rho_L, double u_L, double p_L,
                   double rho_R, double u_R, double p_R,
                   double &F_rho, double &F_rhou, double &F_E);

    // -----------------------------------------------------------------------------
    // Computation helpers
    // -----------------------------------------------------------------------------

    /**
     * Pressure star helper
     *
     * @param rho_L Density on left side [kg/m^3]
     * @param u_L Velocity on left side [m/s]
     * @param p_L Pressure on left side [Pa]
     * @param a_L Acoustic speed on left side [m/s]
     * @param rho_R Density on right side [kg/m^3]
     * @param u_R Velocity on right side [m/s]
     * @param p_R Pressure on right side [Pa]
     * @param a_R Acoustic speed on right side [m/s]
     * @returns Pressure Star (p* [Pa])
     */
    double solve_pressure_star(double rho_L, double u_L, double p_L, double a_L,
                                double rho_R, double u_R, double p_R, double a_R) const;

    /**
     * Compute dissipation (Ismael-Roe 2009)
     *
     * @param rho_L Density on left side [kg/m^3]
     * @param u_L Velocity on left side [m/s]
     * @param p_L Pressure on left side [Pa]
     * @param rho_R Density on right side [kg/m^3]
     * @param u_R Velocity on right side [m/s]
     * @param p_R Pressure on right side [Pa]
     * @param D_rho Output dissipation array for mass
     * @param D_rhou Output dissipation array for momentum
     * @param D_E Output dissipation array for Energy
     */
    void compute_dissipation(double rho_L, double u_L, double p_L,
                             double rho_R, double u_R, double p_R,
                             double &D_rho, double &D_rhou, double &D_E);

    /**
     * Slope Limiter (MC)
     *
     * @param v_minus Left neighbor value
     * @param v_center Cell center value
     * @param v_plus Right neighbor value
     * @return Limited slope value
     */
    double slope_limit(double v_minus, double v_center, double v_plus) const;    
};
#endif // SOLVER_HPP