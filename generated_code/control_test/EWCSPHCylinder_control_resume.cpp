#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include<iostream>
#include<cmath>
#include <string>
#include <iomanip>
#include <fstream>
#include <chrono>
#include <filesystem>
#include <sstream>
#include <vector>
#include <limits>


using namespace std;
string kernel; 
string type; 

// --------------------------------------------
// Timestep
// --------------------------------------------

const double dtMax = 0.001;
const double dtMin = 1.0e-8;
double CFL = 0.15;
double OutputTimeInterval = 0.1;
double Totaltime = 100.0 + OutputTimeInterval;
double HistoryOutputInterval = 0.1;
string outputFolderTag;
string restartSnapshotPath;
int restartStep = 0;
double alphaAVSoundSpeed = 0.0;
double densityDiffusionScale = 0.0;


// ------------------------------------------------------------
// Some Constants
// ------------------------------------------------------------

// Physical constants
const double PI = 3.14159265358979323846;
const double g = 9.81;
const double rho0 = 1000.0;
const double Re = 100.0;  // Reynolds number


// inlet flow conditions
const double inletVelocity = 0.1;  // m/s
const double flowAngle = 0.0;   // 0 degrees
const double inletVelocityX =
    inletVelocity*cos(flowAngle);
const double inletVelocityY =
    inletVelocity*sin(flowAngle);


// Equation of state parameters
const double c0 = 20.0*inletVelocity;
const double gammaEOS = 7.0; // morris EOS = 1.0, Tait EOS = 7.0
const double B = c0*c0*rho0/gammaEOS;


// Cylinder geometry
const double Dcylinder = 0.1;
const double r0 = 0.5*Dcylinder; 
const double R = 20*Dcylinder;


//physical viscosity (m^2/s) for water at 20 degrees C
const double viscosity = inletVelocity*Dcylinder/Re;
const double viscdr0 = 1.0e-5;
const double tvis = 0.01;


//stabilization parameters
double alphaAV = 0.0;
const double betaAV = 0.0;
double deltadifussion = 0.0;


// particle distribution parameters
const int NsupportLayers = 4;
const int Nr = 100;
const int Nbuffer = 6;      // open-boundary buffer rings
int NrTotal = Nr + Nbuffer;
const double dr0 = sqrt(2.0*viscdr0*tvis);
//int NTheta =  round(2*PI*r0/dr0);
int NTheta = 180;
double dTheta0;


vector<double> hlist = {2.0};
/*vector<double> hlist = {
    1.0, 1.2, 1.4, 1.6, 1.8,
    2.0, 2.2, 2.4, 2.6, 2.8,
    3.0, 3.2, 3.4, 3.6, 3.8,
    4.0, 4.2, 4.4, 4.6, 4.8,
    5.0, 5.2, 5.4, 5.6, 5.8,
    6.0, 6.2, 6.4, 6.6, 6.8,
    7.0, 7.2, 7.4, 7.6, 7.8,
    8.0, 8.2, 8.4, 8.6, 8.8,
    9.0, 9.2, 9.4, 9.6, 9.8,
    10.0
};*/

const string pressureFormulation = "symmetric";
// Options:
// "symmetric"
// "difference-hi"
// "difference-hj"
// "difference-average"


// Solid boundary condition setup
// "no-slip"   = impulsively started viscous cylinder
// "free-slip" = potential-flow benchmark
const string boundaryCondition = "no-slip";
const bool useNoSlip = (boundaryCondition == "no-slip");
const string testScenario = useNoSlip ? "viscous" : "potential";



// Open Boundary Condition Setup    
const string outerBoundaryCondition = "riemann";
// Options: "riemann", "zero-gradient"
const string riemannInterpolation = "corrected";
// Options:
// "direct"
// "shepard"
// "corrected"
const string riemannExtrapolation = "linear";
// Options:
// "constant"
// "linear"

bool useGaussianKernel = false;
bool useCubicKernel = false;
bool useWendlandKernel = false;
bool useCompactKernel = false;
bool useSymmetricPressure = false;
bool useDifferenceHiPressure = false;
bool useDifferenceHjPressure = false;
bool useDifferenceAveragePressure = false;
bool useRiemannOuterBoundary = false;
bool useZeroGradientOuterBoundary = false;
bool useDirectInterpolation = false;
bool useShepardInterpolation = false;
bool useCorrectedInterpolation = false;
bool useLinearExtrapolation = false;




// Smoothing length L2 error test
const bool SmoothingLengthTest = false;
const bool excludeInnerTruncation = true;
const bool excludeOuterTruncation = true;


// Kernel consistency test (test A1): partition of unity and kernel-gradient sum
// for the Gaussian, cubic spline and Wendland kernels (O(N^2), all particles).
const bool KernelConsistencyTest = false;   // run test A1 before the time loop
const bool KernelConsistencyOnly = false;   // stop after test A1 (skip time stepping)




// -----------------------------------------------------------------------------------------------------------------------------
// Kernel functions
// -----------------------------------------------------------------------------------------------------------------------------

struct KernelResult {
    double Weight;
    double dWeightX;
    double dWeightY;
};


// -----------------------------------------------------------------------------------------------------------------------------
// Gaussian kernel
// -----------------------------------------------------------------------------------------------------------------------------
KernelResult gaussian(double q, double h, double dirX, double dirY)
{
    KernelResult result;
    double alpha = 1.0 / (PI * h * h);
    const double gradient = -2.0*alpha*q*exp(-q*q)/h;

    result.Weight = alpha*exp(-q*q);
    result.dWeightX = gradient*dirX;
    result.dWeightY = gradient*dirY;

    return result;
}


// -----------------------------------------------------------------------------------------------------------------------------
// Cubic kernel
// -----------------------------------------------------------------------------------------------------------------------------
KernelResult cubicSpline(double q, double h, double dirX, double dirY)
{
    double alpha = 10.0 / (7.0 * PI * h * h);
    KernelResult result;
    if (q<=1.0)
    {
        const double q2 = q*q;
        const double q3 = q2*q;
        const double gradient = alpha*(-3.0*q+2.25*q2)/h;
        result.Weight = alpha*(1.0-1.5*q2+0.75*q3);
        result.dWeightX = gradient*dirX;
        result.dWeightY = gradient*dirY;
    }
    else if (q<=2.0)
    {
        const double support = 2.0-q;
        const double support2 = support*support;
        const double gradient = -0.75*alpha*support2/h;
        result.Weight = alpha*0.25*support2*support;
        result.dWeightX = gradient*dirX;
        result.dWeightY = gradient*dirY;
    }
    else
    {
        result.Weight = 0.0;
        result.dWeightX = 0.0;
        result.dWeightY = 0.0;
    }

    return result;
}

// -----------------------------------------------------------------------------------------------------------------------------
// Wendland kernel
// -----------------------------------------------------------------------------------------------------------------------------
KernelResult Wendland(double q, double h, double dirX, double dirY)
{
    double alpha = 7.0 / (4.0 * PI * h * h);
    KernelResult result;
    if (0.0<=q && q<=2.0)
    {
        result.Weight = alpha*pow(1.0-0.5*q,4)*(2.0*q+1.0);
        result.dWeightX = alpha*(4*pow(1.0-0.5*q,3)*(-0.5)*(2.0*q+1.0)+pow(1.0-0.5*q,4)*2.0)/h * dirX;
        result.dWeightY = alpha*(4*pow(1.0-0.5*q,3)*(-0.5)*(2.0*q+1.0)+pow(1.0-0.5*q,4)*2.0)/h * dirY;
    }
    else
    {
        result.Weight = 0.0;
        result.dWeightX = 0.0;
        result.dWeightY = 0.0;
    }

    return result;
}


// --------------------------------------------------
// Robust 3x3 linear solver with partial pivoting.
// Returns false when A is singular / nearly singular.
// --------------------------------------------------
bool solveLinear(double A[][3], double b[], double X[], int n)
{
    double maxA = 0.0;
    for (int row = 0; row < n; row++)
    {
        for (int col = 0; col < n; col++)
        {
            maxA = max(maxA, abs(A[row][col]));
        }
    }

    if (maxA == 0.0)
    {
        return false;
    }

    const double pivotTolerance = 1e-10 * maxA;

    for (int k = 0; k < n; k++)
    {
        // Find the largest pivot in this column.
        int pivotRow = k;
        double pivotValue = abs(A[k][k]);

        for (int row = k + 1; row < n; row++)
        {
            if (abs(A[row][k]) > pivotValue)
            {
                pivotValue = abs(A[row][k]);
                pivotRow = row;
            }
        }

        if (pivotValue < pivotTolerance)
        {
            return false;
        }

        if (pivotRow != k)
        {
            for (int col = k; col < n; col++)
            {
                swap(A[k][col], A[pivotRow][col]);
            }
            swap(b[k], b[pivotRow]);
        }

        // Elimination below the pivot.
        for (int row = k + 1; row < n; row++)
        {
            double factor = A[row][k] / A[k][k];

            for (int col = k; col < n; col++)
            {
                A[row][col] -= factor * A[k][col];
            }
            b[row] -= factor * b[k];
        }
    }

    // Back substitution.
    for (int row = n - 1; row >= 0; row--)
    {
        if (abs(A[row][row]) < pivotTolerance)
        {
            return false;
        }

        double sum = b[row];
        for (int col = row + 1; col < n; col++)
        {
            sum -= A[row][col] * X[col];
        }

        X[row] = sum / A[row][row];

        if (!isfinite(X[row]))
        {
            return false;
        }
    }

    return true;
}


// --------------------------------------------------
// Create Neighbourlist
// 
// --------------------------------------------------
using NeighbourLists = vector<vector<int>>;

NeighbourLists buildNeighbours(const vector<double>& x,
    const vector<double>& y, const vector<double>& h,
    int first, int last, int count, const string& kernel)
{
    NeighbourLists neighbours(count);
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic,64)
    #endif
    for (int i = first; i < last; ++i) {
        for (int j = 0; j < count; ++j) {
            const double dx = x[i]-x[j], dy = y[i]-y[j];
            const double r2 = dx*dx + dy*dy;
            const double hm = max(h[i], h[j]);
            if (r2 < 1e-14) continue;
            if (useCompactKernel && r2 > 4.0*hm*hm) continue;
            neighbours[i].push_back(j); // Preserve original summation order.
        }
    }
    return neighbours;
}


// --------------------------------------------------
// Calculate adaptive timestep
// 
// --------------------------------------------------



double calculateDt(int Nboundary,
    int Nparticles, int NfluidEnd,
    const vector<double>& x,
    const vector<double>& y,
    const vector<double>& u,
    const vector<double>& v,
    const vector<double>& rho,
    const vector<double>& pressure,

    const vector<double>& dudt,
    const vector<double>& dvdt,
    const vector<double>& h,
    double c0,
    double viscosity,
    const string& kernel,
    const NeighbourLists& neighbours)
    {
        double dtForce = numeric_limits<double>::infinity(); //initialise dtForce to positive infinity (will be replaced if there are any fluid particles)
        double dtCFL = numeric_limits<double>::infinity(); //initialise dtCFL to positive infinity (will be replaced if there are any fluid particles)
        double dtVisc = numeric_limits<double>::infinity(); //initialise dtVisc to positive infinity (will be replaced if there are any fluid particles)
        
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic,64) reduction(min:dtForce,dtCFL,dtVisc)
        #endif

        for (int i = Nboundary; i < NfluidEnd; ++i)
        {
            // Compute dtForce based on acceleration magnitude
            double ax = dudt[i];

            double ay = dvdt[i];

            double accelerationMagnitude =
                sqrt(ax*ax + ay*ay);

            if (accelerationMagnitude > 1e-14)
            {
                double particleDTForce = sqrt(h[i] / accelerationMagnitude);
                dtForce = min(dtForce, particleDTForce);
            }

            // Compute dtCFL based on velocity magnitude
            double maxRelativeSpeed = 0.0;
            const double hi = h[i];
            const double cflRegularization = 0.01*hi*hi;
            const double viscousTimestepScale = 0.5*hi*hi;

            for (int j : neighbours[i])
            {
                double sr = x[i] - x[j];
                double sz = y[i] - y[j];

                double s2 = sr*sr + sz*sz;

                if (s2 < 1e-14)
                {
                    continue;
                }

                if (useCompactKernel && s2 > 4.0*hi*hi)
                {
                    continue;
                }

                double du = u[i] - u[j];

                double dv = v[i] - v[j];

                double VabRab = du*sr + dv*sz;

                double RelativeSpeed = abs(hi*VabRab/(s2 + cflRegularization));

                maxRelativeSpeed = max(maxRelativeSpeed, RelativeSpeed);

            }

            double particleDTCFL = hi / (maxRelativeSpeed + c0);

            dtCFL = min(dtCFL, particleDTCFL);

            // Compute dtVisc based on viscosity
            double maxViscosity = max(viscosity, viscdr0);
            double particleDTVisc = viscousTimestepScale / (max(maxViscosity, 1.0e-14));
            dtVisc = min(dtVisc, particleDTVisc);

        }
        //cout << "Acceleration-based dt = "<< dtForce << endl;
        //cout << "Velocity-based dt = "<< dtCFL << endl;
        //cout << "Viscosity-based dt = "<< dtVisc << endl;

        double adaptivedt = min({dtForce, dtCFL, dtVisc});
        

        return adaptivedt;
        
    }






// --------------------------------------------------
// Cached particle geometry
// --------------------------------------------------
struct CachedPair
{
    int j;

    double rx, ry, r2, viscDenom;
    double hi, hbar;

    double gradX, gradY;
    double gradXi, gradYi;
    double gradXj, gradYj;

    double gradAVX, gradAVY;

    double diffusionGeo;
    double viscGeo;
};

using CachedPairs = vector<vector<CachedPair>>;



// --------------------------------------------------
// Smoothing length L2 error test
// --------------------------------------------------

void runSmoothingLengthL2Test(
    const vector<double>& x,
    const vector<double>& y,
    const vector<double>& Vi,
    const vector<double>& hp,
    const CachedPairs& pairCache,
    int Nboundary,
    int NfluidEnd,
    double Dcylinder,
    double coefh,
    const string& kernel,
    const string& foldername)
{
    const double D = Dcylinder;
    const double a = r0;
    const double a2 = a*a;
    const double U = inletVelocity;

    if (coefh <= 0.0 || NfluidEnd - NTheta < Nboundary)
    {
        throw runtime_error("Invalid test setup or no physical-fluid rings");
    }

    const int lastFluidRing = NfluidEnd - NTheta;
    const double rOuterFluid = hypot(x[lastFluidRing], y[lastFluidRing]);
    const double supportFactor = (kernel == "gaussian") ? 3.0 : 2.0;

    if (kernel != "gaussian" && kernel != "cubic" && kernel != "wendland")
    {
        throw invalid_argument("Unknown SPH kernel: " + kernel);
    }

    ofstream summary("SmoothingLengthL2.csv", ios::app);
    ofstream local(foldername + "/SmoothingLengthLocalError.csv");
    if (!summary || !local)
    {
        throw runtime_error("Cannot write smoothing-length CSV files");
    }
    summary << setprecision(16);
    local << setprecision(16);
    local << "i,x,y,r_over_D,h,dp_over_h,"
             "exactUx,exactUy,exactVx,exactVy,"
             "sphUx,sphUy,sphVx,sphVy,error\n";

    double sumE2 = 0.0;
    double volumeE2 = 0.0;
    double sumV = 0.0;
    double sumH = 0.0;
    double sumDeltaH = 0.0;
    double rMinEvaluated = numeric_limits<double>::infinity();
    double rMaxEvaluated = 0.0;
    int count = 0;
    int excludedInner = 0;
    int excludedOuter = 0;

    for (int i = Nboundary; i < NfluidEnd; ++i)
    {
        const double xi = x[i];
        const double yi = y[i];
        const double s = xi*xi + yi*yi;
        const double ri = sqrt(s);
        const double hi = hp[i];
        const double supportRadius = supportFactor*hi;

        // Check complete kernel support using THIS particle's local h_i.
        if (excludeInnerTruncation && ri - supportRadius < a)
        {
            ++excludedInner;
            continue;
        }
        if (excludeOuterTruncation && ri + supportRadius > rOuterFluid)
        {
            ++excludedOuter;
            continue;
        }

        // Analytical potential-flow velocity-gradient tensor.
        const double s2 = s*s;
        const double s3 = s2*s;
        const double f = xi*xi - yi*yi;
        const double exactUx = -U*a2*(2.0*xi/s2 - 4.0*xi*f/s3);
        const double exactUy =  U*a2*(2.0*yi/s2 + 4.0*yi*f/s3);
        const double exactVx = -2.0*U*a2*(yi/s2 - 4.0*xi*xi*yi/s3);
        const double exactVy = -2.0*U*a2*(xi/s2 - 4.0*xi*yi*yi/s3);

        // Standard uncorrected gradient, using physical-fluid neighbours only.
        double gradUx = 0.0;
        double gradUy = 0.0;
        double gradVx = 0.0;
        double gradVy = 0.0;
        for (const CachedPair& p : pairCache[i])
        {
            const int j = p.j;
            if (j < Nboundary || j >= NfluidEnd)
            {
                continue;
            }
            const double xj = x[j];
            const double yj = y[j];
            const double sj = xj*xj + yj*yj;
            if (sj < a2)
            {
                continue;
            }
            const double sj2 = sj*sj;
            const double uj = U*(1.0 - a2*(xj*xj-yj*yj)/sj2);
            const double vj = -2.0*U*a2*xj*yj/sj2;
            const double Vj = Vi[j];
            gradUx += Vj*uj*p.gradX;
            gradUy += Vj*uj*p.gradY;
            gradVx += Vj*vj*p.gradX;
            gradVy += Vj*vj*p.gradY;
        }

        const double error2 =
            pow(gradUx-exactUx, 2) + pow(gradUy-exactUy, 2) +
            pow(gradVx-exactVx, 2) + pow(gradVy-exactVy, 2);
        const double dpi = hi/coefh;
        const double ViLocal = Vi[i];
        sumE2 += error2;
        volumeE2 += ViLocal*error2;
        sumV += ViLocal;
        sumH += ViLocal*hi;
        sumDeltaH += ViLocal*dpi/hi;
        ++count;
        rMinEvaluated = min(rMinEvaluated, ri);
        rMaxEvaluated = max(rMaxEvaluated, ri);

        local << i << ',' << xi << ',' << yi << ',' << ri/D << ','
              << hi << ',' << dpi/hi << ','
              << exactUx << ',' << exactUy << ',' << exactVx << ',' << exactVy << ','
              << gradUx << ',' << gradUy << ',' << gradVx << ',' << gradVy << ','
              << sqrt(error2) << '\n';
    }

    if (count == 0 || sumV <= 0.0)
    {
        throw runtime_error("No particles with complete local kernel support");
    }

    const double L2 = sqrt(sumE2/count);
    const double L2Area = sqrt(volumeE2/sumV);

    // Retain the 12-column regional CSV schema for plotting compatibility.
    summary << kernel << ',' << coefh << ','
            << "potential_flow,standard,untruncated_fluid,"
            << a/D << ',' << rOuterFluid/D << ',' << count << ','
            << (sumH/sumV)/D << ',' << sumDeltaH/sumV << ','
            << L2 << ',' << L2Area << '\n';

    cout << "ch=" << coefh
         << ", evaluated r/D=[" << rMinEvaluated/D << ',' << rMaxEvaluated/D << ']'
         << ", valid=" << count
         << ", excluded at cylinder=" << excludedInner
         << ", excluded at outer=" << excludedOuter
         << ", L2_area=" << L2Area << " 1/s" << endl;
}




// --------------------------------------------------
// Calculate and cache geometry once
// --------------------------------------------------
CachedPairs makePairCache(
    const NeighbourLists& neighbours,
    const vector<double>& x,
    const vector<double>& y,
    const vector<double>& h,
    int first,
    int last,
    const string& kernel)
{
    CachedPairs cache(neighbours.size());

    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic,64)
    #endif
    for (int i = first; i < last; ++i)
    {
        cache[i].reserve(neighbours[i].size());

        for (int j : neighbours[i])
        {
            const double rx = x[i] - x[j];
            const double ry = y[i] - y[j];
            const double r2 = rx*rx + ry*ry;

            if (r2 < 1e-14)
                continue;

            const double hi = h[i];
            const double hj = h[j];
            const double hmax = max(hi, hj);

            if (useCompactKernel &&
                r2 > 4.0*hmax*hmax)
                continue;

            const double rr = sqrt(r2);
            const double dirX = rx/rr;
            const double dirY = ry/rr;

            KernelResult a{}, b{};

            if (useGaussianKernel)
            {
                a = gaussian(rr/hi, hi, dirX, dirY);
                b = gaussian(rr/hj, hj, dirX, dirY);
            }
            else if (useCubicKernel)
            {
                a = cubicSpline(rr/hi, hi, dirX, dirY);
                b = cubicSpline(rr/hj, hj, dirX, dirY);
            }
            else if (useWendlandKernel)
            {
                a = Wendland(rr/hi, hi, dirX, dirY);
                b = Wendland(rr/hj, hj, dirX, dirY);
            }

            const double hbar = 0.5*(hi + hj);

            const double gradAVX =
                0.5*(a.dWeightX + b.dWeightX);

            const double gradAVY =
                0.5*(a.dWeightY + b.dWeightY);

            // Geometry-only diffusion term
            const double diffusionGeo =
                (rx*a.dWeightX + ry*a.dWeightY)
                /(r2 + 0.01*hi*hi);

            // Geometry-only viscosity term
            const double viscDenom = r2 + 0.01*hbar*hbar;
            const double viscGeo =
                (rx*gradAVX + ry*gradAVY)/viscDenom;

            cache[i].push_back({
                j,
                rx, ry, r2, viscDenom,
                hi, hbar,
                a.dWeightX, a.dWeightY,
                -a.dWeightX, -a.dWeightY,
                b.dWeightX, b.dWeightY,
                gradAVX, gradAVY,
                diffusionGeo, viscGeo
            });
        }
    }

    return cache;
}



// --------------------------------------------------
// Single particle interaction formulation
// --------------------------------------------------
inline void accumulateInteraction(
    int i,
    const CachedPair& p,
    const vector<double>& us,
    const vector<double>& vs,
    const vector<double>& rhos,
    const vector<double>& ps,
    double Vj,
    double& drhoAcc,
    double& duAcc,
    double& dvAcc)
{
    const int j = p.j;

    const double du = us[i] - us[j];
    const double dv = vs[i] - vs[j];

    const double rhoij =
        0.5*(rhos[i] + rhos[j]);

    // --------------------------------------------------
    // Artificial viscosity
    // --------------------------------------------------
    const double vijrij =
        du*p.rx + dv*p.ry;

    double Piij = 0.0;

    if (vijrij < 0.0)
    {
        const double muij =
            p.hbar*vijrij/
            p.viscDenom;

        Piij =
            -alphaAVSoundSpeed*muij/rhoij
            + betaAV*muij*muij/rhoij;
    }

    // --------------------------------------------------
    // Eulerian continuity
    // --------------------------------------------------
    const double velocityDotGradient =
        us[i]*p.gradX + vs[i]*p.gradY;

    const double relativeVelocityDotGradient =
        du*p.gradXj + dv*p.gradYj;

    const double diffusion =
        densityDiffusionScale*p.hi*Vj
        *(rhos[i] - rhos[j])
        *p.diffusionGeo;

    drhoAcc +=
        -Vj*(rhos[j]-rhos[i])*velocityDotGradient
        +rhos[i]*Vj*relativeVelocityDotGradient
        +diffusion;


    // --------------------------------------------------
    // Pressure gradient
    // --------------------------------------------------

    double pressureAccX = 0.0;
    double pressureAccY = 0.0;
    const double pressureScale = Vj/rhos[i];

    if (useSymmetricPressure)
    {
        // Original variable-resolution pressure formulation

        pressureAccX =
            pressureScale *
            (
                ps[i]*p.gradXj
                + ps[j]*p.gradX
            );

        pressureAccY =
            pressureScale *
            (
                ps[i]*p.gradYj
                + ps[j]*p.gradY
            );
    }
    else if (useDifferenceHiPressure)
    {
        // Difference-based pressure gradient using hi

        pressureAccX =
            pressureScale *
            (ps[j]-ps[i])*p.gradX;

        pressureAccY =
            pressureScale *
            (ps[j]-ps[i])*p.gradY;
    }
    else if (useDifferenceHjPressure)
    {
        // Difference-based pressure gradient using hj

        pressureAccX =
            Vj/rhos[i] *
            (ps[j]-ps[i])*p.gradXj;

        pressureAccY =
            Vj/rhos[i] *
            (ps[j]-ps[i])*p.gradYj;
    }
    else if (useDifferenceAveragePressure)
    {
        // Difference-based pressure gradient
        // using averaged kernel gradient

        pressureAccX =
            Vj/rhos[i] *
            (ps[j]-ps[i])*p.gradAVX;

        pressureAccY =
            Vj/rhos[i] *
            (ps[j]-ps[i])*p.gradAVY;
    }
    else
    {
        throw invalid_argument("Unknown pressure formulation");
    }

    // --------------------------------------------------
    // Eulerian momentum
    // --------------------------------------------------

    duAcc -=
        Vj*(us[j]-us[i])*velocityDotGradient
        + pressureAccX
        + Vj*rhos[j]*Piij*p.gradAVX;

    dvAcc -=
        Vj*(vs[j]-vs[i])*velocityDotGradient
        + pressureAccY
        + Vj*rhos[j]*Piij*p.gradAVY;


    // --------------------------------------------------
    // Physical viscosity
    // --------------------------------------------------
    const double rhoMean =
        0.5*(rhos[i] + rhos[j]);

    const double massJ =
        rhos[j]*Vj;

    // Morris Viscosity
    const double viscCoeff =
        2.0*viscosity*massJ
        *p.viscGeo/rhoMean;

    duAcc += viscCoeff*du;
    dvAcc += viscCoeff*dv;

    // Monaghan & Gingold Viscosity
    /*const double viscCoeff =
        2.0*viscosity*massJ*vijrij
        /((p.r2 + 0.01*p.hbar*p.hbar)*rhoMean);     
    
    duAcc += viscCoeff*p.gradAVX;
    dvAcc += viscCoeff*p.gradAVY;*/
}



// ------------------------------------------------------------
// solve Q in radial function
// ------------------------------------------------------------

double target = (R-r0)/dr0;

double radialSum(double qA, int N)
{
    if (abs(qA - 1.0) < 1.0e-12)
    {
        return N;
    }

    return (pow(qA, N) - 1.0) / (qA - 1.0);
}


// Geometry-only boundary neighbourhoods: fixed Eulerian positions and smoothing lengths.
// These lists are built once and reused at every integration stage.
using BoundaryNeighbours = vector<vector<int>>;

BoundaryNeighbours buildBoundaryNeighbours(
    const vector<double>& x, const vector<double>& y,
    const vector<double>& xghost, const vector<double>& yghost,
    const vector<double>& hp, int Nboundary, int NfluidEnd,
    int NTheta, const string& kernel, bool ghostPoints)
{
    const int count = ghostPoints ? Nboundary : NTheta;
    BoundaryNeighbours result(count);
    const double support = useGaussianKernel ? 3.0 : 2.0;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic,64)
    #endif
    for (int k = 0; k < count; ++k)
    {
        const int i = ghostPoints ? k : NfluidEnd - NTheta + k;
        const double xi = ghostPoints ? xghost[k] : x[i];
        const double yi = ghostPoints ? yghost[k] : y[i];
        const double radius2 = support*support*hp[i]*hp[i];
        for (int j = Nboundary; j < NfluidEnd; ++j)
        {
            const double dx = xi-x[j], dy = yi-y[j];
            if (dx*dx + dy*dy <= radius2)
                result[k].push_back(j);
        }
    }
    return result;
}



// --------------------------------------------------
// Compute mDBC interpolation for a ghost particle
// --------------------------------------------------

void interpolateMDBC(
    int i,
    int Nboundary,
    int NfluidEnd,
    int NTheta,
    const BoundaryNeighbours& boundaryNeighbours,

    const vector<double>& xState,
    const vector<double>& yState,
    const vector<double>& rhoState,

    const vector<double>& xGhost,
    const vector<double>& yGhost,

    const vector<double>& Vi,
    const vector<double>& hp,

    const string& kernel,

    double& rhoGhostOut,
    double& drhoGhostXOut,
    double& drhoGhostYOut,
    double& rhoBoundaryOut)
{
    const int matrixSize = 3;

    double A[matrixSize][matrixSize] = {0.0};
    double b[matrixSize] = {0.0};
    double X[matrixSize] = {0.0};

    int neighborCount = 0;

    double shepardNumerator = 0.0;
    double shepardDenominator = 0.0;

    double h = hp[i];

    for (int j : boundaryNeighbours[i])
    {
        double rx =
            xGhost[i] - xState[j];

        double ry =
            yGhost[i] - yState[j];

        double r2 =
            rx*rx + ry*ry;

        if (useCompactKernel &&
            r2 > 4.0*h*h)
        {
            continue;
        }

        double distance = sqrt(r2);
        double q = distance/h;

        // Optional Gaussian truncation
        if (useGaussianKernel && q > 3.0)
        {
            continue;
        }

        double dirX = 0.0;
        double dirY = 0.0;

        if (distance > 1.0e-14)
        {
            dirX = rx/distance;
            dirY = ry/distance;
        }

        KernelResult result;

        if (useGaussianKernel)
        {
            result =
                gaussian(q,h,dirX,dirY);
        }
        else if (useCubicKernel)
        {
            result =
                cubicSpline(q,h,dirX,dirY);
        }
        else if (useWendlandKernel)
        {
            result =
                Wendland(q,h,dirX,dirY);
        }
        else
        {
            throw invalid_argument(
                "Kernel must be gaussian, cubic, or wendland.");
        }

        if (abs(result.Weight) < 1.0e-14)
        {
            continue;
        }

        if (!isfinite(rhoState[j]) ||
            rhoState[j] <= 0.0)
        {
            continue;
        }

        neighborCount++;

        // Fixed Eulerian particle/control volume
        double Vj = Vi[j];

        // Shepard interpolation
        shepardNumerator +=
            rhoState[j]*
            result.Weight*
            Vj;

        shepardDenominator +=
            result.Weight*
            Vj;

        // x_j - x_g and y_j - y_g
        double dx =
            -rx;

        double dy =
            -ry;

        double dA[matrixSize][matrixSize] =
        {
            {
                result.Weight*Vj,
                result.Weight*Vj*dx,
                result.Weight*Vj*dy
            },
            {
                result.dWeightX*Vj,
                result.dWeightX*Vj*dx,
                result.dWeightX*Vj*dy
            },
            {
                result.dWeightY*Vj,
                result.dWeightY*Vj*dx,
                result.dWeightY*Vj*dy
            }
        };

        double db[matrixSize] =
        {
            rhoState[j]*
            result.Weight*Vj,

            rhoState[j]*
            result.dWeightX*Vj,

            rhoState[j]*
            result.dWeightY*Vj
        };

        for (int row = 0;
             row < matrixSize;
             ++row)
        {
            for (int column = 0;
                 column < matrixSize;
                 ++column)
            {
                A[row][column] +=
                    dA[row][column];
            }

            b[row] +=
                db[row];
        }
    }

    const int minMdbcNeighbors = 4;
    const double dryTolerance = 1.0e-12;
    const double supportTolerance = 0.4;

    bool hasFluid =
        shepardDenominator >
        dryTolerance;

    bool hasGoodSupport =
        shepardDenominator >
        supportTolerance;

    bool solved = false;

    if (hasGoodSupport &&
        neighborCount >= minMdbcNeighbors)
    {
        solved =
            solveLinear(
                A,b,X,matrixSize);
    }

    if (!hasFluid)
    {
        rhoGhostOut = rho0;

        drhoGhostXOut = 0.0;
        drhoGhostYOut = 0.0;
    }
    else if (solved)
    {
        rhoGhostOut = X[0];

        drhoGhostXOut = X[1];
        drhoGhostYOut = X[2];
    }
    else
    {
        rhoGhostOut =
            shepardNumerator/
            shepardDenominator;

        drhoGhostXOut = 0.0;
        drhoGhostYOut = 0.0;
    }

    rhoBoundaryOut =
        rhoGhostOut
        + drhoGhostXOut*
          (xState[i] - xGhost[i])
        + drhoGhostYOut*
          (yState[i] - yGhost[i]);

    // only prevent nonphysical density
    rhoBoundaryOut =
        max(rhoBoundaryOut,
            1.0e-6*rho0);
}



// --------------------------------------------------
// Stationary free-slip cylinder: u_n = 0 and du_t/dn ~ 0.
// -------------------------------------------------


void applyCylinderFreeSlip(
    int i, int NTheta, int Nboundary,
    const vector<double>& theta,
    vector<double>& u,
    vector<double>& v)
{
    const int j =
        Nboundary
        + max(0, i/NTheta-1)*NTheta
        + i%NTheta;

    const double th = theta[i];

    const double nx = cos(th);
    const double ny = sin(th);

    const double tx = -sin(th);
    const double ty =  cos(th);

    // Tangential velocity obtained from numerical fluid solution
    const double ut =
        u[j]*tx + v[j]*ty;

    // No penetration
    const double un =
        (i < NTheta) ? 0.0 :
        -(u[j]*nx + v[j]*ny);

    u[i] = un*nx + ut*tx;
    v[i] = un*ny + ut*ty;
}


void applyCylinderBoundary(
    int i, int NTheta, int Nboundary,
    const vector<double>& theta,
    vector<double>& uState,
    vector<double>& vState)
{
    if (useNoSlip)
    {
        uState[i] = 0.0;
        vState[i] = 0.0;
    }
    else
    {
        applyCylinderFreeSlip(
            i, NTheta, Nboundary,
            theta, uState, vState);
    }
}




// ------------------------------------------------------------
// Riemann Invariants
// ------------------------------------------------------------

void applyRiemannBufferBoundary(
    vector<double>& u,
    vector<double>& v,
    vector<double>& rho,
    const vector<double>& x,
    const vector<double>& y,
    const vector<double>& Vi,
    const vector<double>& hBoundary,
    const vector<double>& theta,
    int NTheta,
    int Nboundary,
    int NfluidEnd,
    int Nr,
    int NrTotal,
    const string& kernel,
    const BoundaryNeighbours& bufferNeighbours)
{
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic,64)
    #endif
    for (int k = 0; k < NTheta; ++k)
    {
        // Last physical-fluid particle
            // at the same theta
            int interface = Nboundary + (Nr-1)*NTheta + k;

            double nx = cos(theta[interface]);
            double ny = sin(theta[interface]);

            double tx = -ny;
            double ty =  nx;

            double sumW = 0.0;
            double rhoInt = 0.0;
            double uInt = 0.0;
            double vInt = 0.0;

            double Sx = 0.0;
            double Sy = 0.0;

            double Sxx = 0.0;
            double Sxy = 0.0;
            double Syy = 0.0;

            double rhoX = 0.0;
            double rhoY = 0.0;

            double uX = 0.0;
            double uY = 0.0;

            double vX = 0.0;
            double vY = 0.0;

            for (int j : bufferNeighbours[k])
            {
                double dx = x[interface] - x[j];
                double dy = y[interface] - y[j];

                double r2 = dx*dx + dy*dy;
                double r = sqrt(r2);

                double q = r/hBoundary[interface];

                if (useCompactKernel && q > 2.0)
                {
                    continue;
                }

                if (useGaussianKernel && q > 3.0)
                {
                    continue;
                }

                double dirX = 0.0;
                double dirY = 0.0;

                if (r > 1.0e-14)
                {
                    dirX = dx/r;
                    dirY = dy/r;
                }

                KernelResult result;

                if (useGaussianKernel)
                {
                    result =
                        gaussian(
                            q,
                            hBoundary[interface],
                            dirX,
                            dirY);
                }
                else if (useCubicKernel)
                {
                    result =
                        cubicSpline(
                            q,
                            hBoundary[interface],
                            dirX,
                            dirY);
                }
                else if (useWendlandKernel)
                {
                    result =
                        Wendland(
                            q,
                            hBoundary[interface],
                            dirX,
                            dirY);
                }
                else
                {
                    throw invalid_argument(
                        "Kernel must be gaussian, cubic, or wendland.");
                }

                double wV =
                    result.Weight * Vi[j];

                sumW += wV;

                rhoInt += rho[j] * wV;

                uInt += u[j] * wV;

                vInt +=  v[j] * wV;

                // Relative coordinates normalised by local h
                const double dxLocal =
                    (x[j] - x[interface])/hBoundary[interface];

                const double dyLocal =
                    (y[j] - y[interface])/hBoundary[interface];

                // Geometric moments
                Sx += dxLocal*wV;
                Sy += dyLocal*wV;

                Sxx += dxLocal*dxLocal*wV;
                Sxy += dxLocal*dyLocal*wV;
                Syy += dyLocal*dyLocal*wV;

                // Density moments
                rhoX += rho[j]*dxLocal*wV;
                rhoY += rho[j]*dyLocal*wV;

                // Velocity moments
                uX += u[j]*dxLocal*wV;
                uY += u[j]*dyLocal*wV;

                vX += v[j]*dxLocal*wV;
                vY += v[j]*dyLocal*wV;
            }

            if (useDirectInterpolation)
            {
                rhoInt = rho[interface];
                uInt   = u[interface];
                vInt   = v[interface];
            }
            else if (sumW <= 1.0e-14)
            {
                // Fallback: insufficient kernel support
                rhoInt = rho[interface];
                uInt   = u[interface];
                vInt   = v[interface];
            }
            else if (useShepardInterpolation)
            {
                // Original zeroth-order interpolation
                rhoInt /= sumW;
                uInt   /= sumW;
                vInt   /= sumW;
            }
            else if (useCorrectedInterpolation)
            {
                // First-order correction matrix
                double A[3][3] =
                {
                    {sumW, Sx,  Sy},
                    {Sx,   Sxx, Sxy},
                    {Sy,   Sxy, Syy}
                };

                double b[3] = {1.0, 0.0, 0.0};
                double X[3] = {0.0, 0.0, 0.0};

                const bool solved =
                    solveLinear(A, b, X, 3);

                if (solved)
                {
                    const double rhoCorrected =
                        X[0]*rhoInt
                        + X[1]*rhoX
                        + X[2]*rhoY;

                    const double uCorrected =
                        X[0]*uInt
                        + X[1]*uX
                        + X[2]*uY;

                    const double vCorrected =
                        X[0]*vInt
                        + X[1]*vX
                        + X[2]*vY;

                    if (isfinite(rhoCorrected) &&
                        rhoCorrected > 0.0 &&
                        isfinite(uCorrected) &&
                        isfinite(vCorrected))
                    {
                        rhoInt = rhoCorrected;
                        uInt   = uCorrected;
                        vInt   = vCorrected;
                    }
                    else
                    {
                        // Fallback to Shepard
                        rhoInt /= sumW;
                        uInt   /= sumW;
                        vInt   /= sumW;
                    }
                }
                else
                {
                    // Fallback: singular correction matrix
                    rhoInt /= sumW;
                    uInt   /= sumW;
                    vInt   /= sumW;
                }
            }
            else
            {
                throw invalid_argument(
                    "Unknown Riemann interpolation");
            }

            // Far field
            double unFar =
                inletVelocityX*nx
                + inletVelocityY*ny;

            double utFar =
                inletVelocityX*tx
                + inletVelocityY*ty;

            // Interior physical state
            double unInterior =
                uInt*nx + vInt*ny;

            double utInterior =
                uInt*tx + vInt*ty;

            
            

            // --------------------------------------------------
            // Riemann invariants
            // --------------------------------------------------

            double Jplus;
            double Jminus;


            if (gammaEOS == 1.0)
            {
                // =================================================
                // Morris linear EOS: constant sound speed
                // =================================================

                const double rhoSafe = max(rhoInt, 1.0e-6*rho0);

                Jplus = unInterior + c0*log(rhoSafe/rho0);

                // Far-field density is rho0
                Jminus = unFar;

            }
            else
            {
                // =================================================
                // Nonlinear Tait EOS
                // =================================================

                const double cInterior =
                    c0*pow(
                        rhoInt/rho0,
                        0.5*(gammaEOS-1.0));

                Jplus = unInterior + 2.0*cInterior/(gammaEOS-1.0);

                Jminus = unFar - 2.0*c0/(gammaEOS-1.0);

            }


            // --------------------------------------------------
            // Radial gradient of outgoing Riemann invariant
            // --------------------------------------------------

            double dJplusdr = 0.0;

            const double rInterface =
                sqrt(
                    x[interface]*x[interface]
                    + y[interface]*y[interface]);

            if (useLinearExtrapolation && Nr >= 3)
            {
                // One radial ring inside the interface

                const int jInner =
                    interface - NTheta;

                const double rInner =
                    sqrt(
                        x[jInner]*x[jInner]
                        + y[jInner]*y[jInner]);

                const double unInterface =
                    u[interface]*nx
                    + v[interface]*ny;

                const double unInner =
                    u[jInner]*nx
                    + v[jInner]*ny;

                double JplusInterface;
                double JplusInner;

                if (gammaEOS == 1.0)
                {
                    // Morris linear EOS

                    JplusInterface =
                        unInterface
                        + c0*log(rho[interface]/rho0);

                    JplusInner =
                        unInner
                        + c0*log(rho[jInner]/rho0);
                }
                else
                {
                    // Nonlinear Tait EOS

                    const double cInterface =
                        c0*pow(
                            rho[interface]/rho0,
                            0.5*(gammaEOS-1.0));

                    const double cInner =
                        c0*pow(
                            rho[jInner]/rho0,
                            0.5*(gammaEOS-1.0));

                    JplusInterface =
                        unInterface
                        + 2.0*cInterface/(gammaEOS-1.0);

                    JplusInner =
                        unInner
                        + 2.0*cInner/(gammaEOS-1.0);
                }

                const double dr =
                    rInterface - rInner;

                if (dr > 1.0e-14)
                {
                    dJplusdr =
                        (JplusInterface-JplusInner)/dr;
                }
            }

            // --------------------------------------------------
            // Assign buffer particle properties
            // --------------------------------------------------

            for (int ir = Nr + 1; ir <= NrTotal; ++ir)
            {
                const int i =
                    Nboundary + (ir-1)*NTheta + k;

                const double rBuffer =
                    sqrt(
                        x[i]*x[i]
                        + y[i]*y[i]);

                // Extrapolate outgoing Riemann invariant

                double JplusBuffer = Jplus;

                if (useRiemannOuterBoundary && useLinearExtrapolation)
                {
                    JplusBuffer =
                        Jplus
                        + dJplusdr*(rBuffer-rInterface);
                }


                // --------------------------------------------------
                // Riemann reconstruction
                // --------------------------------------------------

                double unBuffer;
                double rhoBuffer;

                if (gammaEOS == 1.0)
                {
                    // Morris linear EOS

                    unBuffer =
                        0.5*(JplusBuffer + Jminus);

                    rhoBuffer =
                        rho0*exp(
                            (JplusBuffer-Jminus)/(2.0*c0));
                }
                else
                {
                    // Nonlinear Tait EOS

                    unBuffer =
                        0.5*(JplusBuffer + Jminus);

                    const double cBuffer =
                        max(
                            0.25*(gammaEOS-1.0)
                            *(JplusBuffer-Jminus),
                            1.0e-8);

                    rhoBuffer =
                        rho0*pow(
                            cBuffer/c0,
                            2.0/(gammaEOS-1.0));
                }


                // --------------------------------------------------
                // Open boundary condition
                // --------------------------------------------------

                if (useZeroGradientOuterBoundary)
                {
                    if (unFar < 0.0)
                    {
                        // Inflow: retain Riemann reconstruction

                        rho[i] = rhoBuffer;

                        u[i] = unBuffer*nx + utFar*tx;

                        v[i] = unBuffer*ny + utFar*ty;
                    }
                    else
                    {
                        // Outflow: zero-gradient extrapolation

                        rho[i] = rhoInt;
                        u[i]   = uInt;
                        v[i]   = vInt;
                    }
                }
                else
                {
                    // Riemann boundary

                    rho[i] = rhoBuffer;

                    double utBuffer;

                    if (unFar < 0.0)
                    {
                        utBuffer = utFar;
                    }
                    else
                    {
                        utBuffer = utInterior;
                    }

                    u[i] =
                        unBuffer*nx + utBuffer*tx;

                    v[i] =
                        unBuffer*ny + utBuffer*ty;
                }
            }



    }
}


// ------------------------------------------------------------
// Potential-flow comparison
//
// Velocity comparison:
//   layer 0 = cylinder boundary
//   layer 1 = first fluid ring
//   layer 2 = second fluid ring
//
// Force comparison:
//   pressure + viscous + total force on cylinder boundary
// ------------------------------------------------------------
void PotentialFlowComparison(
    double t,
    int timestep,

    const vector<double>& r,
    const vector<double>& theta,
    const vector<double>& x,
    const vector<double>& y,

    const vector<double>& u,
    const vector<double>& v,
    const vector<double>& pressure,

    int NTheta,
    int Nboundary,

    double r0,
    double dTheta,
    double rhoInf,
    double UInf,
    double Dcylinder,

    ofstream& localFile,
    ofstream& globalFile)
{
    const int Nlayers = 3;

    const double dynamicPressure =
        0.5*rhoInf*UInf*UInf;

    const double forceReference =
        dynamicPressure*Dcylinder;

    const double mu =
        rhoInf*viscosity;


    // ========================================================
    // Integrated SPH forces
    // ========================================================

    double FxPressureSPH = 0.0;
    double FyPressureSPH = 0.0;

    double FxViscousSPH = 0.0;
    double FyViscousSPH = 0.0;

    double FxExact = 0.0;
    double FyExact = 0.0;


    // ========================================================
    // Loop around cylinder
    // ========================================================

    for (int k = 0; k < NTheta; ++k)
    {
        const int iBoundary = k;

        const double th =
            theta[iBoundary];

        const double beta =
            th - flowAngle;

        const double nx =
            cos(th);

        const double ny =
            sin(th);

        const double tx =
            -sin(th);

        const double ty =
            cos(th);

        const double ds =
            r0*dTheta;


        // ====================================================
        // Analytical pressure
        // ====================================================

        const double CpExact =
            1.0
            - 4.0*sin(beta)*sin(beta);

        const double pExact =
            dynamicPressure*CpExact;


        // ====================================================
        // SPH pressure
        // ====================================================

        const double pSPH =
            pressure[iBoundary];

        const double CpSPH =
            pSPH/dynamicPressure;


        // ====================================================
        // Pressure errors
        // ====================================================

        const double errorPressure =
            pSPH - pExact;

        const double errorCp =
            CpSPH - CpExact;


        // ====================================================
        // Local pressure force
        // ====================================================

        const double dFxPressureSPH =
            -pSPH*nx*ds;

        const double dFyPressureSPH =
            -pSPH*ny*ds;


        const double dFxPressureExact =
            -pExact*nx*ds;

        const double dFyPressureExact =
            -pExact*ny*ds;


        // ====================================================
        // Local viscous force
        //
        // Free-slip:
        //
        // tau = mu * (utFluid - utWall) / dr
        //
        // For ideal free-slip this should be approximately zero.
        // ====================================================

        const int j =
            Nboundary + k;

        const double dr =
            r[j] - r[iBoundary];


        const double utWall =
            u[iBoundary]*tx
            + v[iBoundary]*ty;


        const double utFluid =
            u[j]*tx
            + v[j]*ty;


        const double tauWall =
            mu*(utFluid - utWall)/dr;


        const double dFxViscousSPH =
            tauWall*tx*ds;

        const double dFyViscousSPH =
            tauWall*ty*ds;


        // ====================================================
        // Local total force
        // ====================================================

        const double dFxSPH =
            dFxPressureSPH
            + dFxViscousSPH;

        const double dFySPH =
            dFyPressureSPH
            + dFyViscousSPH;


        // Potential flow has no viscous wall force

        const double dFxExact =
            dFxPressureExact;

        const double dFyExact =
            dFyPressureExact;


        // ====================================================
        // Local force magnitudes
        // ====================================================

        const double dFPressureSPH =
            sqrt(
                dFxPressureSPH*dFxPressureSPH
                +
                dFyPressureSPH*dFyPressureSPH
            );


        const double dFViscousSPH =
            sqrt(
                dFxViscousSPH*dFxViscousSPH
                +
                dFyViscousSPH*dFyViscousSPH
            );


        const double dFSPH =
            sqrt(
                dFxSPH*dFxSPH
                +
                dFySPH*dFySPH
            );


        const double dFExact =
            sqrt(
                dFxExact*dFxExact
                +
                dFyExact*dFyExact
            );


        // ====================================================
        // Local force coefficients
        // ====================================================

        const double localForceReference =
            dynamicPressure*ds;


        const double CfxLocalSPH =
            dFxSPH/localForceReference;

        const double CfyLocalSPH =
            dFySPH/localForceReference;

        const double CFLocalSPH =
            dFSPH/localForceReference;



        const double CfxLocalExact =
            dFxExact/localForceReference;

        const double CfyLocalExact =
            dFyExact/localForceReference;

        const double CFLocalExact =
            dFExact/localForceReference;


        // ====================================================
        // Local force errors
        // ====================================================

        const double errorFx =
            dFxSPH - dFxExact;

        const double errorFy =
            dFySPH - dFyExact;


        const double errorForceMagnitude =
            dFSPH - dFExact;


        const double absErrorForceMagnitude =
            abs(errorForceMagnitude);


        const double errorForceVector =
            sqrt(
                errorFx*errorFx
                +
                errorFy*errorFy
            );


        const double errorCfx =
            CfxLocalSPH - CfxLocalExact;

        const double errorCfy =
            CfyLocalSPH - CfyLocalExact;

        const double errorCF =
            CFLocalSPH - CFLocalExact;


        // ====================================================
        // Accumulate global forces
        // ====================================================

        FxPressureSPH +=
            dFxPressureSPH;

        FyPressureSPH +=
            dFyPressureSPH;


        FxViscousSPH +=
            dFxViscousSPH;

        FyViscousSPH +=
            dFyViscousSPH;


        FxExact +=
            dFxExact;

        FyExact +=
            dFyExact;


        // ====================================================
        // Velocity comparison
        // boundary + first two fluid rings
        // ====================================================

        for (int layer = 0;
             layer < Nlayers;
             ++layer)
        {
            const int i =
                (layer == 0) ? k : Nboundary + (layer-1)*NTheta + k;


            const double ri =
                r[i];

            const double thi =
                theta[i];

            const double ct =
                cos(thi);

            const double st =
                sin(thi);

            const double betai =
                thi - flowAngle;


            // ================================================
            // Analytical potential-flow velocity
            // ================================================

            const double a2r2 =
                (r0*r0)/(ri*ri);


            const double urExact =
                UInf
                *(1.0 - a2r2)
                *cos(betai);


            const double utExact =
                -UInf
                *(1.0 + a2r2)
                *sin(betai);


            const double uExact =
                urExact*ct
                - utExact*st;


            const double vExact =
                urExact*st
                + utExact*ct;


            // ================================================
            // SPH polar velocity
            // ================================================

            const double urSPH =
                u[i]*ct
                + v[i]*st;


            const double utSPH =
                -u[i]*st
                + v[i]*ct;


            // ================================================
            // Velocity magnitude
            // ================================================

            const double velocitySPH =
                sqrt(
                    u[i]*u[i]
                    +
                    v[i]*v[i]
                );


            const double velocityExact =
                sqrt(
                    uExact*uExact
                    +
                    vExact*vExact
                );


            // ================================================
            // Component errors
            // ================================================

            const double errorU =
                u[i] - uExact;

            const double errorV =
                v[i] - vExact;

            const double errorUr =
                urSPH - urExact;

            const double errorUt =
                utSPH - utExact;


            // ================================================
            // Velocity magnitude error
            // ================================================

            const double errorVelocityMagnitude =
                velocitySPH
                - velocityExact;


            const double absErrorVelocityMagnitude =
                abs(errorVelocityMagnitude);


            // ================================================
            // Full vector velocity error
            // ================================================

            const double errorVelocityVector =
                sqrt(
                    errorU*errorU
                    +
                    errorV*errorV
                );


            const double errorVelocityVectorNormalized =
                errorVelocityVector/UInf;


            // ================================================
            // Velocity coefficients
            // ================================================

            const double CuSPH =
                u[i]/UInf;

            const double CvSPH =
                v[i]/UInf;

            const double CurSPH =
                urSPH/UInf;

            const double CutSPH =
                utSPH/UInf;

            const double CVelocitySPH =
                velocitySPH/UInf;


            const double CuExact =
                uExact/UInf;

            const double CvExact =
                vExact/UInf;

            const double CurExact =
                urExact/UInf;

            const double CutExact =
                utExact/UInf;

            const double CVelocityExact =
                velocityExact/UInf;


            // ================================================
            // Coefficient errors
            // ================================================

            const double errorCu =
                CuSPH - CuExact;

            const double errorCv =
                CvSPH - CvExact;

            const double errorCur =
                CurSPH - CurExact;

            const double errorCut =
                CutSPH - CutExact;

            const double errorCVelocity =
                CVelocitySPH
                - CVelocityExact;


            string particleType;

            if (layer == 0)
            {
                particleType =
                    "boundary";
            }
            else
            {
                particleType =
                    "fluid";
            }


            // ================================================
            // Write velocity comparison
            // ================================================

            localFile
                << t << ","
                << timestep << ","

                << k << ","
                << layer << ","
                << particleType << ","
                << i << ","

                << thi << ","
                << thi*180.0/PI << ","

                << ri << ","
                << x[i] << ","
                << y[i] << ","

                // SPH velocity
                << u[i] << ","
                << v[i] << ","
                << urSPH << ","
                << utSPH << ","
                << velocitySPH << ","

                // Exact velocity
                << uExact << ","
                << vExact << ","
                << urExact << ","
                << utExact << ","
                << velocityExact << ","

                // Errors
                << errorU << ","
                << errorV << ","
                << errorUr << ","
                << errorUt << ","

                << errorVelocityMagnitude << ","
                << absErrorVelocityMagnitude << ","

                << errorVelocityVector << ","
                << errorVelocityVectorNormalized << ","

                // Coefficients
                << CuSPH << ","
                << CvSPH << ","
                << CurSPH << ","
                << CutSPH << ","
                << CVelocitySPH << ","

                << CuExact << ","
                << CvExact << ","
                << CurExact << ","
                << CutExact << ","
                << CVelocityExact << ","

                << errorCu << ","
                << errorCv << ","
                << errorCur << ","
                << errorCut << ","
                << errorCVelocity << ",";


            // ================================================
            // Pressure / force only for cylinder boundary
            // ================================================

            if (layer == 0)
            {
                localFile

                    << pSPH << ","
                    << pExact << ","

                    << CpSPH << ","
                    << CpExact << ","

                    << errorPressure << ","
                    << errorCp << ","

                    << tauWall << ","

                    // pressure force
                    << dFxPressureSPH << ","
                    << dFyPressureSPH << ","
                    << dFPressureSPH << ","

                    // viscous force
                    << dFxViscousSPH << ","
                    << dFyViscousSPH << ","
                    << dFViscousSPH << ","

                    // total SPH
                    << dFxSPH << ","
                    << dFySPH << ","
                    << dFSPH << ","

                    // exact
                    << dFxExact << ","
                    << dFyExact << ","
                    << dFExact << ","

                    // errors
                    << errorFx << ","
                    << errorFy << ","
                    << errorForceMagnitude << ","
                    << absErrorForceMagnitude << ","
                    << errorForceVector << ","

                    // coefficients
                    << CfxLocalSPH << ","
                    << CfyLocalSPH << ","
                    << CFLocalSPH << ","

                    << CfxLocalExact << ","
                    << CfyLocalExact << ","
                    << CFLocalExact << ","

                    << errorCfx << ","
                    << errorCfy << ","
                    << errorCF;
            }
            else
            {
                // Keep the same number of columns for fluid layers
                for (int column = 0; column < 32; ++column)
                {
                    localFile << ",";
                }
            }

            localFile << endl;
        }
    }


    // ========================================================
    // GLOBAL FORCE
    // ========================================================

    const double FxSPH =
        FxPressureSPH
        + FxViscousSPH;

    const double FySPH =
        FyPressureSPH
        + FyViscousSPH;


    // ========================================================
    // Force magnitudes
    // ========================================================

    const double FPressureSPH =
        sqrt(
            FxPressureSPH*FxPressureSPH
            +
            FyPressureSPH*FyPressureSPH
        );


    const double FViscousSPH =
        sqrt(
            FxViscousSPH*FxViscousSPH
            +
            FyViscousSPH*FyViscousSPH
        );


    const double FSPH =
        sqrt(
            FxSPH*FxSPH
            +
            FySPH*FySPH
        );


    const double FExact =
        sqrt(
            FxExact*FxExact
            +
            FyExact*FyExact
        );


    // ========================================================
    // Pressure coefficients
    // ========================================================

    const double CDPressureSPH =
        FxPressureSPH/forceReference;

    const double CLPressureSPH =
        FyPressureSPH/forceReference;

    const double CFPressureSPH =
        FPressureSPH/forceReference;


    // ========================================================
    // Viscous coefficients
    // ========================================================

    const double CDViscousSPH =
        FxViscousSPH/forceReference;

    const double CLViscousSPH =
        FyViscousSPH/forceReference;

    const double CFViscousSPH =
        FViscousSPH/forceReference;


    // ========================================================
    // Total SPH coefficients
    // ========================================================

    const double CDSPH =
        FxSPH/forceReference;

    const double CLSPH =
        FySPH/forceReference;

    const double CFSPH =
        FSPH/forceReference;


    // ========================================================
    // Exact coefficients
    // ========================================================

    const double CDExact =
        FxExact/forceReference;

    const double CLExact =
        FyExact/forceReference;

    const double CFExact =
        FExact/forceReference;


    // ========================================================
    // Global errors
    // ========================================================

    const double errorFx =
        FxSPH - FxExact;

    const double errorFy =
        FySPH - FyExact;

    const double errorF =
        FSPH - FExact;


    const double errorCD =
        CDSPH - CDExact;

    const double errorCL =
        CLSPH - CLExact;

    const double errorCF =
        CFSPH - CFExact;


    // ========================================================
    // Write global CSV
    // ========================================================

    globalFile
        << t << ","
        << timestep << ","

        // pressure
        << FxPressureSPH << ","
        << FyPressureSPH << ","
        << FPressureSPH << ","

        << CDPressureSPH << ","
        << CLPressureSPH << ","
        << CFPressureSPH << ","

        // viscous
        << FxViscousSPH << ","
        << FyViscousSPH << ","
        << FViscousSPH << ","

        << CDViscousSPH << ","
        << CLViscousSPH << ","
        << CFViscousSPH << ","

        // total SPH
        << FxSPH << ","
        << FySPH << ","
        << FSPH << ","

        << CDSPH << ","
        << CLSPH << ","
        << CFSPH << ","

        // exact
        << FxExact << ","
        << FyExact << ","
        << FExact << ","

        << CDExact << ","
        << CLExact << ","
        << CFExact << ","

        // error
        << errorFx << ","
        << errorFy << ","
        << errorF << ","

        << errorCD << ","
        << errorCL << ","
        << errorCF

        << endl;
}




// ------------------------------------------------------------
// Output Parameters
// ------------------------------------------------------------

vector<double> r;
vector<double> theta;


vector<double> PGauss;
vector<double> PCubic;
vector<double> PWedn;
vector<double> dPGaussX;
vector<double> dPGaussY;
vector<double> dPCubicX;
vector<double> dPCubicY;
vector<double> dPWednX;
vector<double> dPWednY;
vector<double> drhodtGauss;
vector<double> drhodtCubic;
vector<double> drhodtWedn;
vector<double> hp;


vector<double> x;
vector<double> y;

vector<double> u;
vector<double> v;

vector<double> xnew;
vector<double> ynew;

vector<double> unew;
vector<double> vnew;

vector<double> rho;
vector<double> rhonew;

//vector<double> drhodtexact;
//vector<double> pressureexact;

vector<double> pressure;
vector<double> pressurenew;

vector<double> drhodt;

vector<double> dudt;
vector<double> dvdt;

vector<double> xghost;
vector<double> yghost;
vector<double> rhoghost;
vector<double> drhoghostX;
vector<double> drhoghostY;

vector<double> xhalf;
vector<double> yhalf;
vector<double> uhalf;
vector<double> vhalf;
vector<double> rhohalf;

vector<double> drhodthalf;
vector<double> pressurehalf;
vector<double> dudthalf;
vector<double> dvdthalf;

vector<double> mass;
vector<double> Vi;

vector<double> vorticity;













// -----------------------------------------------------------------------------------------------------------------------------
// -----------------------------------------------------------------------------------------------------------------------------
// Main Program
// -----------------------------------------------------------------------------------------------------------------------------
// -----------------------------------------------------------------------------------------------------------------------------

double parseDoubleArgument(const string& option, const string& value)
{
    size_t parsedLength = 0;
    const double parsed = stod(value, &parsedLength);
    if (parsedLength != value.size() || !isfinite(parsed))
    {
        throw invalid_argument("Invalid value for " + option + ": " + value);
    }
    return parsed;
}

int parseIntArgument(const string& option, const string& value)
{
    size_t parsedLength = 0;
    const long parsed = stol(value, &parsedLength);
    if (parsedLength != value.size() ||
        parsed < numeric_limits<int>::min() ||
        parsed > numeric_limits<int>::max())
    {
        throw invalid_argument("Invalid value for " + option + ": " + value);
    }
    return static_cast<int>(parsed);
}

vector<string> splitCsvFields(const string& line)
{
    vector<string> fields;
    string field;
    stringstream stream(line);
    while (getline(stream, field, ','))
        fields.push_back(field);
    return fields;
}

double loadRestartSnapshot(
    const string& path,
    vector<double>& x,
    vector<double>& y,
    vector<double>& rho,
    vector<double>& u,
    vector<double>& v)
{
    ifstream input(path);
    if (!input)
        throw runtime_error("Cannot open restart snapshot: " + path);

    string line;
    for (int i = 0; i < 4; ++i)
        if (!getline(input, line))
            throw runtime_error("Incomplete restart snapshot: " + path);

    if (!getline(input, line))
        throw runtime_error("Restart snapshot has no time row: " + path);
    const vector<string> timeFields = splitCsvFields(line);
    if (timeFields.size() < 2 || timeFields[0] != "t")
        throw runtime_error("Invalid restart snapshot time row: " + path);
    double time = stod(timeFields[1]);
    const string snapshotName = filesystem::path(path).stem().string();
    const size_t timeMarker = snapshotName.rfind("_t_");
    if (timeMarker != string::npos)
    {
        const double filenameTime = stod(snapshotName.substr(timeMarker + 3));
        if (abs(filenameTime - time) > 5.0e-7)
            time = filenameTime;
    }

    if (!getline(input, line))
        throw runtime_error("Restart snapshot has no particle header: " + path);

    vector<char> seen(x.size(), false);
    size_t count = 0;
    while (getline(input, line))
    {
        if (line.empty())
            continue;
        const vector<string> fields = splitCsvFields(line);
        if (fields.size() < 10)
            throw runtime_error("Invalid particle row in restart snapshot: " + path);
        const int id = stoi(fields[0]);
        if (id < 0 || static_cast<size_t>(id) >= x.size() || seen[id])
            throw runtime_error("Invalid or duplicate particle ID in restart snapshot: " + path);
        seen[id] = true;
        ++count;
        x[id] = stod(fields[1]);
        y[id] = stod(fields[2]);
        rho[id] = stod(fields[4]);
        u[id] = stod(fields[8]);
        v[id] = stod(fields[9]);
    }

    if (count != x.size())
        throw runtime_error("Restart snapshot particle count does not match this case: " + path);
    return time;
}

int main(int argc, char* argv[])
{
    for (int i = 1; i < argc; ++i)
    {
        const string option = argv[i];
        if (i + 1 >= argc)
        {
            throw invalid_argument("Missing value for " + option);
        }
        const string value = argv[++i];

        if (option == "--delta")
            deltadifussion = parseDoubleArgument(option, value);
        else if (option == "--alpha-av")
            alphaAV = parseDoubleArgument(option, value);
        else if (option == "--ntheta")
            NTheta = parseIntArgument(option, value);
        else if (option == "--cfl")
            CFL = parseDoubleArgument(option, value);
        else if (option == "--history-interval")
            HistoryOutputInterval = parseDoubleArgument(option, value);
        else if (option == "--total-time")
            Totaltime = parseDoubleArgument(option, value);
        else if (option == "--output-interval")
            OutputTimeInterval = parseDoubleArgument(option, value);
        else if (option == "--output-folder-tag")
            outputFolderTag = value;
        else if (option == "--restart-snapshot")
            restartSnapshotPath = value;
        else if (option == "--restart-step")
            restartStep = parseIntArgument(option, value);
        else
            throw invalid_argument("Unknown option: " + option);
    }

    if (deltadifussion < 0.0 || alphaAV < 0.0 ||
        NTheta <= 0 || CFL <= 0.0 || Totaltime <= 0.0 ||
        OutputTimeInterval <= 0.0 || HistoryOutputInterval <= 0.0 ||
        restartStep < 0)
    {
        throw invalid_argument(
            "delta, alpha-av, total-time, and output-interval must be non-negative/positive; "
            "ntheta must be positive");
    }
    dTheta0 = 2.0*PI/NTheta;
    alphaAVSoundSpeed = alphaAV*c0;
    densityDiffusionScale = 2.0*deltadifussion*c0;

    if (boundaryCondition != "no-slip" &&
    boundaryCondition != "free-slip")
    {
        throw invalid_argument(
            "boundaryCondition must be no-slip or free-slip");
    }
    auto start = std::chrono::high_resolution_clock::now();
    
    #ifdef _OPENMP
    cout << "OpenMP enabled" << endl;
    cout << "Max OpenMP threads: "
        << omp_get_max_threads() << endl;
    #else
    cout << "OpenMP disabled" << endl;
    #endif

    cout<<"enter the kernel to be used (gaussian, cubic, wendland): ";
    cin>>kernel;

    if (kernel != "gaussian" &&
    kernel != "cubic" &&
    kernel != "wendland")
    {
        throw invalid_argument(
            "Invalid kernel. Use gaussian, cubic, or wendland."
        );
    }

    useGaussianKernel = kernel == "gaussian";
    useCubicKernel = kernel == "cubic";
    useWendlandKernel = kernel == "wendland";
    useCompactKernel = useCubicKernel || useWendlandKernel;
    useSymmetricPressure = pressureFormulation == "symmetric";
    useDifferenceHiPressure = pressureFormulation == "difference-hi";
    useDifferenceHjPressure = pressureFormulation == "difference-hj";
    useDifferenceAveragePressure = pressureFormulation == "difference-average";
    useRiemannOuterBoundary = outerBoundaryCondition == "riemann";
    useZeroGradientOuterBoundary = outerBoundaryCondition == "zero-gradient";
    useDirectInterpolation = riemannInterpolation == "direct";
    useShepardInterpolation = riemannInterpolation == "shepard";
    useCorrectedInterpolation = riemannInterpolation == "corrected";
    useLinearExtrapolation = riemannExtrapolation == "linear";

    if (!(useSymmetricPressure || useDifferenceHiPressure ||
          useDifferenceHjPressure || useDifferenceAveragePressure) ||
        !(useRiemannOuterBoundary || useZeroGradientOuterBoundary) ||
        !(useDirectInterpolation || useShepardInterpolation ||
          useCorrectedInterpolation))
    {
        throw invalid_argument("Invalid pressure or open-boundary formulation");
    }

    
    int Nh = hlist.size();

    if (SmoothingLengthTest)
    {
        ofstream out("SmoothingLengthL2.csv");

        out << "kernel,ch,field,method,region,"
            << "r_min_over_D,r_max_over_D,count,"
            << "h_over_D,delta_over_h,L2,L2_area\n";
    }

    /*if (SmoothingLengthTest)
    {
        ofstream out("SmoothingLengthL2.csv");

        out << "kernel,ch,field,method,count,"
            "h_over_D,delta_over_h,L2,L2_area\n";
    }*/

    double qAlow = 0.0;
    double qAhigh = 2.0;
    double maxiter = 1000;
    double tolerance = 1.0e-6;
    double qA = 1.0;
    
    for (int iter = 0; iter < maxiter; ++iter)
    {
        double qAmid = 0.5*(qAlow+qAhigh);
        double error = radialSum(qAmid, Nr) - target;

        if (abs(error) < tolerance)
        {
            qA = qAmid;
            break;
        }
        if (radialSum(qAmid,Nr) < target)
        {
            qAlow = qAmid;
        }
        else
        {
            qAhigh = qAmid;
        }

        qA = qAmid;
        
    }

    double Apolar = log(qA);
    double Bpolar = dr0/(qA-1);

    cout << "qA = " << qA << endl;
    cout << "Apolar = " << Apolar << endl;
    cout << "Bpolar = " << Bpolar << endl;
    cout << "================================" << endl;
    cout << "" << endl;

    for (int m = 0; m < Nh; m++)
    {   

        // ------------------------------------------------------------
        // Generate folder
        // ------------------------------------------------------------
        
        string foldername = outputFolderTag;
        if (foldername.empty())
        {
            foldername =
                boundaryCondition + to_string(CFL) + "_Re_"
                + to_string(inletVelocity*Dcylinder/viscosity)
                + "_EWCSPH_Ch_" + to_string(hlist[m])
                + "_Nr_" + to_string(Nr) + "_Nth_" + to_string(NTheta)
                + "_AV_" + to_string(alphaAV)
                + "_del_" + to_string(deltadifussion)
                + "_vis_" + to_string(viscosity)
                + "_" + pressureFormulation
                + "_" + outerBoundaryCondition
                + "_" + riemannInterpolation
                + "_" + riemannExtrapolation
                + "_" + to_string(Nbuffer)
                + "_" + to_string(R/Dcylinder) + "D";
        }

                    //system(("mkdir -p " + foldername).c_str());
                filesystem::create_directories(foldername);

            

            // Remove previous CSV output from this exact simulation folder.
            for (const auto& entry :
                std::filesystem::directory_iterator(foldername))
                {
                    if (entry.is_regular_file() &&
                        entry.path().extension() == ".csv")
                    {
                        std::filesystem::remove(entry.path());
                    }
                }

            cout << "Previous CSV files deleted from: "
                << foldername << '\n';




        // ------------------------------------------------------------
        // Generate particles
        // ------------------------------------------------------------

        int i = 0;


        // ============================================================
        // 1. Physical cylinder wall
        // ============================================================

        double rp = r0;

        for (int k = 0; k < NTheta; ++k)
        {
            double thetap = k*dTheta0;

            double xp = rp*cos(thetap);
            double yp = rp*sin(thetap);

            r.push_back(rp);
            theta.push_back(thetap);

            x.push_back(xp);
            y.push_back(yp);

            /*cout << "ID: " << i
                << "  Type: Boundary"
                << "  r: " << rp
                << "  theta: " << thetap
                << "  x: " << xp
                << "  y: " << yp
                << endl;*/

            i++;
        }

        

        // ============================================================
        // 2. Interior support rings
        // ============================================================

        int NsupportStart = i;

        for (int layer = 1;
            layer <= NsupportLayers;
            ++layer)
        {

            double rpSupport = 2.0*r0 - (Bpolar*(pow(qA,layer)-1.0)+r0);

            if (rpSupport <= 0.0)
            {
                throw runtime_error(
                    "NsupportLayers too large: "
                    "support ring reaches r <= 0."
                );
            }

            for (int k = 0;
                k < NTheta;
                ++k)
            {
                double thetap =
                    k*dTheta0;

                double xp =
                    rpSupport*cos(thetap);

                double yp =
                    rpSupport*sin(thetap);

                r.push_back(rpSupport);
                theta.push_back(thetap);

                x.push_back(xp);
                y.push_back(yp);

                /*cout << "ID: " << i
                    << "  Type: Support"
                    << "  Layer: " << layer
                    << "  r: " << rpSupport
                    << "  theta: " << thetap
                    << "  x: " << xp
                    << "  y: " << yp
                    << endl;*/

                i++;
            }
        }


        int Nboundary = i;

        // ============================================================
        // 3. Fluid 
        // ============================================================

        for (int ir = 1; ir <= NrTotal; ++ir) //change ir <= NrTotal for expanding buffer particle and disable (4)
        {
            double rp =
                Bpolar*(pow(qA,ir)-1.0)
                + r0;

            //double rp =
                //r0 + ir*(R-r0)/Nr;

            for (int k = 0; k < NTheta; ++k)
            {
                double thetap =
                    k*dTheta0;

                double xp =
                    rp*cos(thetap);

                double yp =
                    rp*sin(thetap);

                r.push_back(rp);
                theta.push_back(thetap);

                x.push_back(xp);
                y.push_back(yp);

                /*cout << "ID: " << i
                    << "  Type: "
                    << ((ir <= Nr) ? "Fluid" : "Buffer")
                    << "  r: " << rp
                    << "  theta: " << thetap
                    << "  x: " << xp
                    << "  y: " << yp
                    << endl;*/

                i++;
            }
        }


        /*// ============================================================
        // 4. Outer buffer rings
        // ============================================================
        const double rInterface = Bpolar*(pow(qA,Nr)-1.0) + r0;

        for (int ir = Nr + 1; ir <= NrTotal; ++ir) //this is for mirrored outer buffer particles
        {
            //Mirror the corresponding inner fluid ring
            const int irmirror = 2*Nr - ir;
            const double rmirror = Bpolar*(pow(qA,irmirror)-1.0) + r0;

            double rp = 2 * rInterface - rmirror; //mirrored position

            for (int k = 0; k < NTheta; ++k)
            {
                double thetap =
                    k*dTheta0;

                double xp =
                    rp*cos(thetap);

                double yp =
                    rp*sin(thetap);

                r.push_back(rp);
                theta.push_back(thetap);

                x.push_back(xp);
                y.push_back(yp);

                /*cout << "ID: " << i
                    << "  Type: "
                    << ((ir <= Nr) ? "Fluid" : "Buffer")
                    << "  r: " << rp
                    << "  theta: " << thetap
                    << "  x: " << xp
                    << "  y: " << yp
                    << endl;

                i++;
            }
        }*/

        


        // ============================================================
        // Fluid / buffer bookkeeping
        // ============================================================

        int NfluidEnd = Nboundary + Nr*NTheta;

        int Nfluid = NfluidEnd - Nboundary;

        int NbaseParticles = i;

        int NbufferParticles = NbaseParticles - NfluidEnd;

        int NsupportParticles = Nboundary - NsupportStart;

        int Nparticles = i;


        cout << endl;

        cout << "NTheta            = "
            << NTheta << endl;

        cout << "Nboundary         = "
            << Nboundary << endl;

        cout << "Nfluid            = "
            << Nfluid << endl;

        cout << "NbufferParticles  = "
            << NbufferParticles << endl;

        cout << "NsupportLayers    = "
            << NsupportLayers << endl;

        cout << "NsupportParticles = "
            << NsupportParticles << endl;

        cout << "NsupportStart     = "
            << NsupportStart << endl;

        cout << "Nparticles        = "
            << Nparticles << endl;


        

        // ------------------------------------------------------------
        // Save simulation constants for post-processing
        // ------------------------------------------------------------
        {
            string constantsFilename = foldername + "/SimulationConstants.csv";
            ofstream constantsFile(constantsFilename);

            constantsFile << setprecision(17);
            constantsFile << "Name,Value" << endl;

            constantsFile << "boundaryCondition,"
              << boundaryCondition << endl;

            constantsFile << "testScenario,"
                        << testScenario << endl;

            constantsFile << "initialCondition,"
                        << (useNoSlip ? "uniform" : "potential-flow")
                        << endl;

            constantsFile << "dtMax," << dtMax << endl;
            constantsFile << "dtMin," << dtMin << endl;
            constantsFile << "CFL," << CFL << endl;
            constantsFile << "Totaltime," << Totaltime << endl;
            constantsFile << "OutputTimeInterval," << OutputTimeInterval << endl;
            constantsFile << "HistoryOutputInterval," << HistoryOutputInterval << endl;
            constantsFile << "caseTag," << outputFolderTag << endl;
            //constantsFile << "waterheight," << waterheight << endl;
            constantsFile << "PI," << PI << endl;
            constantsFile << "g," << g << endl;
            constantsFile << "rho0," << rho0 << endl;
            constantsFile << "inletVelocity," << inletVelocity << endl;
            constantsFile << "flowAngleRad," << flowAngle << endl;
            constantsFile << "flowAngleDeg," << flowAngle*180.0/PI << endl;
            constantsFile << "inletVelocityX," << inletVelocityX << endl;
            constantsFile << "inletVelocityY," << inletVelocityY << endl;
            constantsFile << "c0," << c0 << endl;
            constantsFile << "gammaEOS," << gammaEOS << endl;
            constantsFile << "B," << B << endl;
            constantsFile << "viscosity," << viscosity << endl;
            constantsFile << "tvis," << tvis << endl;
            constantsFile << "Dcylinder," << Dcylinder << endl;
            constantsFile << "r0," << r0 << endl;
            constantsFile << "R," << R << endl;
            constantsFile << "dr0," << dr0 << endl;
            constantsFile << "alphaAV," << alphaAV << endl;
            constantsFile << "deltadifussion," << deltadifussion << endl;
            constantsFile << "Nr," << Nr << endl;
            constantsFile << "Nbuffer," << Nbuffer << endl;
            constantsFile << "NrTotal," << NrTotal << endl;
            constantsFile << "NTheta," << NTheta << endl;
            constantsFile << "dTheta0," << dTheta0 << endl;
            constantsFile << "qA," << qA << endl;
            constantsFile << "Apolar," << Apolar << endl;
            constantsFile << "Bpolar," << Bpolar << endl;
            constantsFile << "Nboundary," << Nboundary << endl;
            constantsFile << "NfluidEnd," << NfluidEnd << endl;
            constantsFile << "Nfluid," << Nfluid << endl;
            constantsFile << "NbufferParticles," << NbufferParticles << endl;
            constantsFile << "Nparticles," << Nparticles << endl;
            
            constantsFile << "NparticlesSolver,"
                << Nparticles << endl;

            constantsFile << "NsupportLayers,"
                        << NsupportLayers << endl;

            constantsFile << "NsupportParticles,"
                        << NsupportParticles << endl;

            constantsFile << "NsupportStart,"
                        << NsupportStart << endl;

            // Derived metadata for MATLAB post-processing only
            constantsFile << "hasCylinder," << (Nboundary > 0 ? 1 : 0) << endl;
            constantsFile << "Reynolds," << Re << endl;
            constantsFile << "kernel," << kernel << endl;
            constantsFile << "Nh," << Nh << endl;

            for (int ih = 0; ih < Nh; ++ih)
            {
                constantsFile << "hCoefficient_" << ih << "," << hlist[ih] << endl;
            }

            constantsFile.close();

            cout << "Simulation constants saved to: "
                << constantsFilename << endl;
        }
        
        
        double coefh = hlist[m];

        double L2PGauss = 0.0;
        double L2PCubic = 0.0;
        double L2PWedn = 0.0;

        double L2drhodtGauss = 0.0;
        double L2drhodtCubic = 0.0;
        double L2drhodtWedn = 0.0;

        double L2normPGauss = 0.0;
        double L2normPCubic = 0.0;
        double L2normPWedn = 0.0;

        // Kernel-gradient consistency: G_i = sum_j gradW_ij V_j -> 0
        // Error is made dimensionless with h_i: e_i = h_i |G_i|
        // "All"      : every fluid particle (includes truncated support near the boundaries)
        // "Interior" : only particles whose 3h support is not cut by the cylinder / outer ring
        double L2GGauss = 0.0, L2GCubic = 0.0, L2GWedn = 0.0;
        double L2GGaussInt = 0.0, L2GCubicInt = 0.0, L2GWednInt = 0.0;
        double L2normGGauss = 0.0, L2normGCubic = 0.0, L2normGWedn = 0.0;
        double L2normGGaussInt = 0.0, L2normGCubicInt = 0.0, L2normGWednInt = 0.0;
        int NconsistencyInterior = 0;

        double L2normdrhodtGauss = 0.0;
        double L2normdrhodtCubic = 0.0;
        double L2normdrhodtWedn = 0.0;

        


        u.resize(Nparticles);
        v.resize(Nparticles);
        rho.resize(Nparticles);

        PGauss.resize(Nparticles);
        PCubic.resize(Nparticles);
        PWedn.resize(Nparticles);

        dPGaussX.resize(Nparticles);
        dPGaussY.resize(Nparticles);

        dPCubicX.resize(Nparticles);
        dPCubicY.resize(Nparticles);

        dPWednX.resize(Nparticles);
        dPWednY.resize(Nparticles);

        drhodtGauss.resize(Nparticles);
        drhodtCubic.resize(Nparticles);
        drhodtWedn.resize(Nparticles);

        mass.resize(Nparticles);
        Vi.resize(Nparticles);

        hp.resize(Nparticles);

        pressure.resize(Nparticles);

        drhodt.resize(Nparticles);
        dudt.resize(Nparticles);
        dvdt.resize(Nparticles);

        //drhodtexact.resize(Nparticles);
        //pressureexact.resize(Nparticles);

        xhalf.resize(Nparticles);
        yhalf.resize(Nparticles);
        rhohalf.resize(Nparticles);
        uhalf.resize(Nparticles);
        vhalf.resize(Nparticles);
        drhodthalf.resize(Nparticles);
        pressurehalf.resize(Nparticles);
        dudthalf.resize(Nparticles);
        dvdthalf.resize(Nparticles);

        xnew.resize(Nparticles);
        ynew.resize(Nparticles);

        unew.resize(Nparticles);
        vnew.resize(Nparticles);

        rhonew.resize(Nparticles);

        xghost.resize(Nboundary);
        yghost.resize(Nboundary);

        rhoghost.resize(Nboundary);
        drhoghostX.resize(Nboundary);
        drhoghostY.resize(Nboundary);

        vorticity.resize(Nparticles);





// --------------------------------------------------
// Initial conditions
// 
// --------------------------------------------------


        for (int i = Nboundary; i < Nparticles; ++i)
        {
            double ri = r[i];
            double th = theta[i];

            double ct = cos(th);
            double st = sin(th);

            double beta = th - flowAngle;

            double a2r2 =
                (r0*r0)/(ri*ri);

            double ur =
                inletVelocity
                *(1.0 - a2r2)
                *cos(beta);

            double ut =
                -inletVelocity
                *(1.0 + a2r2)
                *sin(beta);

            if (useNoSlip)
            {
                u[i] = inletVelocityX;
                v[i] = inletVelocityY;
            }
            else
            {
                u[i] = ur*ct - ut*st;
                v[i] = ur*st + ut*ct;
            }


            double pInitial =
                0.5*rho0*
                (
                    inletVelocity*inletVelocity
                    - u[i]*u[i]
                    - v[i]*v[i]
                );

            rho[i] =
                rho0*
                pow(
                    1.0 + pInitial/B,
                    1.0/gammaEOS
                );

            /*rho[i] = useNoSlip ? rho0 :
                rho0*pow(1.0 + pInitial/B, 1.0/gammaEOS);*/


            //pressureexact[i] = useNoSlip ? 0.0 : pInitial;
            //drhodtexact[i] = 0.0;
        }

        for (int i = 0;
            i < Nboundary;
            ++i)
        {
            u[i] = 0.0;
            v[i] = 0.0;

            rho[i] = rho0;

            //drhodtexact[i] = 0.0;
            //pressureexact[i] = 0.0;
        }

        for (int i = 0; i < Nboundary; ++i)
        {
            double nx = cos(theta[i]);
            double ny = sin(theta[i]);

            if (i < NTheta)
            {
                // Cylinder wall: keep ghost point on fluid side
                double dg = r[Nboundary + i] - r[i];

                xghost[i] = x[i] + dg*nx;
                yghost[i] = y[i] + dg*ny;
            }
            else
            {
                // Inner boundary: reflect across cylinder surface
                xghost[i] = x[i] + 2.0*(r0-r[i])*nx;
                yghost[i] = y[i] + 2.0*(r0-r[i])*ny;
            }
        }

        for (int i = 0; i < Nboundary; ++i)
        {
            applyCylinderBoundary(i, NTheta, Nboundary, theta, u, v);
        }
       


            



        // ----------------------------------------------
        // Calculate Vi, mass and h for ALL particles
        // ----------------------------------------------

        for (int i = 0; i < Nparticles; i++)
        {
            int ir = i/NTheta;

            double dri;
            double rin, rout;

            if (ir == 0)
            {
                // Cylinder wall
                if (NsupportLayers > 0)
                {
                    rin = 0.5*(r[i] + r[i + NTheta]);
                }
                else
                {
                    rin = r[i]- 0.5*(r[i+Nboundary]-r[i]);
                }

                rout = 0.5*(r[i] + r[i+Nboundary]);

            }
            else if (i < Nboundary)
            {
                // Inner boundary particles
                if (ir == NsupportLayers)
                {

                    if (r[i] - 0.5*(r[i - NTheta] - r[i]) > 0.0)
                    {
                        // Extend half-spacing inward
                        rin = r[i] - 0.5*(r[i - NTheta] - r[i]);
                    }
                    else
                    {
                        // Stop at the innermost particle
                        rin = r[i];
                    }

                    rout = 0.5*(r[i] + r[i - NTheta]);



                }
                else
                {
                    rin =
                        0.5*(r[i] + r[i + NTheta]);

                    rout =
                        0.5*(r[i] + r[i - NTheta]);


                }
            }
            else if (ir == NsupportLayers + 1)
            {
                // First fluid ring

                rin = 0.5*(r0+r[i]);
                rout = 0.5*(r[i] + r[i + NTheta]);


            }
            else if (ir == NsupportLayers + NrTotal)
            {
                // Last outer buffer ring
                rin =
                    0.5*(r[i] + r[i - NTheta]);

                rout = r[i] + 0.5*(r[i] - r[i - NTheta]);


            }
            else
            {
                // Other fluid and buffer rings

                rin =
                    0.5*(r[i] + r[i - NTheta]);

                rout =
                    0.5*(r[i] + r[i + NTheta]);

                
            }

            dri = rout - rin;

            if (rin < 0.0 || dri <= 0.0)
            {
                throw runtime_error("Invalid radial control volume");
            }

            Vi[i] =
                0.5*(rout*rout-rin*rin)*dTheta0;

            mass[i] =
                rho[i]*Vi[i];

            double drthetai =
                r[i]*dTheta0;

            double dpi =
                sqrt(dri*drthetai);

            hp[i] =
                coefh*dpi;
        }

        double restartTime = 0.0;
        if (!restartSnapshotPath.empty())
        {
            restartTime = loadRestartSnapshot(
                restartSnapshotPath, x, y, rho, u, v);
            cout << "Restarted from t = " << setprecision(17)
                 << restartTime << ", timestep " << restartStep << endl;
        }

 // Cache fixed ghost-point and open-boundary neighbourhoods once.
        const BoundaryNeighbours mdbcNeighbours = buildBoundaryNeighbours(
            x, y, xghost, yghost, hp, Nboundary, NfluidEnd,
            NTheta, kernel, true);
        const BoundaryNeighbours riemannNeighbours = buildBoundaryNeighbours(
            x, y, xghost, yghost, hp, Nboundary, NfluidEnd,
            NTheta, kernel, false);

// Build once after fluid, buffer and support smoothing lengths are assigned.
        const NeighbourLists neighbours = buildNeighbours(
            x, y, hp, Nboundary, NfluidEnd, Nparticles, kernel);
        // Precalculate all geometry-dependent coefficients once.
        const CachedPairs pairCache = makePairCache(
            neighbours, x, y, hp, Nboundary, NfluidEnd, kernel);

        if (SmoothingLengthTest)
        {
            runSmoothingLengthL2Test(
                x, y, Vi, hp, pairCache,
                Nboundary, NfluidEnd,
                Dcylinder, coefh, kernel, foldername
            );

            continue;
        }


// ----------------------------------------------
// kernel consistency check (test A1)
// ----------------------------------------------

        if (KernelConsistencyTest)
        for (int i = Nboundary; i < NfluidEnd; i++)
        {
            PGauss[i] = 0.0;
            PCubic[i] = 0.0;
            PWedn[i] = 0.0;

            dPGaussX[i] = 0.0;
            dPGaussY[i] = 0.0; 

            dPCubicX[i] = 0.0;
            dPCubicY[i] = 0.0;

            dPWednX[i] = 0.0;
            dPWednY[i] = 0.0;

            drhodtGauss[i] = 0.0;
            drhodtCubic[i] = 0.0;
            drhodtWedn[i] = 0.0;
          

            for (int j = 0 ; j < Nparticles; j++)

            {

                double Vj = Vi[j];
                double mj = mass[j];

                double dx = x[i]-x[j];
                double dy = y[i]-y[j]; 

                double r2 = dx*dx+dy*dy;

                double s = sqrt(r2);
                double q = s/hp[i];              

                double du = u[i]-u[j];
                double dv = v[i]-v[j];

                double dirX = 0.0;
                double dirY = 0.0;


                if (r2>0.0)
                {
                    dirX = dx/s;
                    dirY = dy/s;
                }

                KernelResult result;

                result = gaussian(q, hp[i], dirX, dirY);
                PGauss[i] += result.Weight*Vj;
                dPGaussX[i] += result.dWeightX*Vj;
                dPGaussY[i] += result.dWeightY*Vj;
                drhodtGauss[i] += mj*(du*result.dWeightX+dv*result.dWeightY);
                
                result = cubicSpline(q, hp[i], dirX, dirY);
                PCubic[i] += result.Weight*Vj;
                dPCubicX[i] += result.dWeightX*Vj;
                dPCubicY[i] += result.dWeightY*Vj;
                drhodtCubic[i] += mj*(du*result.dWeightX+dv*result.dWeightY);

                result = Wendland(q, hp[i], dirX, dirY);
                PWedn[i] += result.Weight*Vj;
                dPWednX[i] += result.dWeightX*Vj;
                dPWednY[i] += result.dWeightY*Vj;
                drhodtWedn[i] += mj*(du*result.dWeightX+dv*result.dWeightY);

        
            }

            L2PGauss += (PGauss[i]-1.0)*(PGauss[i]-1.0);
            L2PCubic += (PCubic[i]-1.0)*(PCubic[i]-1.0);
            L2PWedn += (PWedn[i]-1.0)*(PWedn[i]-1.0); 

            // ----- kernel-gradient error h_i |G_i| (target 0) -----
            {
                const double h2 = hp[i]*hp[i];
                const double eG = h2*(dPGaussX[i]*dPGaussX[i] + dPGaussY[i]*dPGaussY[i]);
                const double eC = h2*(dPCubicX[i]*dPCubicX[i] + dPCubicY[i]*dPCubicY[i]);
                const double eW = h2*(dPWednX[i]*dPWednX[i] + dPWednY[i]*dPWednY[i]);

                // all fluid particles, including truncated support near the boundaries
                L2GGauss += eG;
                L2GCubic += eC;
                L2GWedn  += eW;

                // interior only: 3h support (widest kernel) not cut by wall / outer ring
                const double ri = sqrt(x[i]*x[i] + y[i]*y[i]);
                const double supportG = 3.0*hp[i];
                const double rOuterFluid = r[NfluidEnd - 1];
                if (ri - supportG >= r0 && ri + supportG <= rOuterFluid)
                {
                    L2GGaussInt += eG;
                    L2GCubicInt += eC;
                    L2GWednInt  += eW;
                    NconsistencyInterior++;
                }
            }
            //L2drhodtGauss += (drhodtGauss[i]-drhodtexact[i])*(drhodtGauss[i]-drhodtexact[i]);
            //L2drhodtCubic += (drhodtCubic[i]-drhodtexact[i])*(drhodtCubic[i]-drhodtexact[i]);
            //L2drhodtWedn += (drhodtWedn[i]-drhodtexact[i])*(drhodtWedn[i]-drhodtexact[i]);
            
        }
        L2normPGauss = sqrt(L2PGauss/(Nfluid));
        L2normPCubic = sqrt(L2PCubic/(Nfluid));
        L2normPWedn = sqrt(L2PWedn/(Nfluid));

        L2normGGauss = sqrt(L2GGauss/Nfluid);
        L2normGCubic = sqrt(L2GCubic/Nfluid);
        L2normGWedn  = sqrt(L2GWedn/Nfluid);
        if (NconsistencyInterior > 0)
        {
            L2normGGaussInt = sqrt(L2GGaussInt/NconsistencyInterior);
            L2normGCubicInt = sqrt(L2GCubicInt/NconsistencyInterior);
            L2normGWednInt  = sqrt(L2GWednInt/NconsistencyInterior);
        }
        if (KernelConsistencyTest)
        {
            cout << "Kernel consistency (h/dp = " << coefh << "):" << endl
                 << "  L2(P-1)   Gauss " << L2normPGauss << "  Cubic " << L2normPCubic << "  Wendland " << L2normPWedn << endl
                 << "  L2(h|G|)  Gauss " << L2normGGauss << "  Cubic " << L2normGCubic << "  Wendland " << L2normGWedn << endl
                 << "  interior  Gauss " << L2normGGaussInt << "  Cubic " << L2normGCubicInt << "  Wendland " << L2normGWednInt
                 << "  (" << NconsistencyInterior << " particles)" << endl;
        }

        //L2normdrhodtGauss = sqrt(L2drhodtGauss/(Nfluid));
        //L2normdrhodtCubic = sqrt(L2drhodtCubic/(Nfluid));
        //L2normdrhodtWedn = sqrt(L2drhodtWedn/(Nfluid)); 
       
        

        

        // ------------------------------------------------------------
        // Save particle positions
        // ------------------------------------------------------------

        string filename =
            foldername  +  "/particles" + "_hdp_"+ to_string(coefh)+".csv";

        ofstream file(filename);


        // ------------------------------------------------------------
        // Simulation / particle information
        // ------------------------------------------------------------

        file << "dr0" << "," << dr0 << endl;
        file << "r0" << "," << r0 << endl;
        file << "R" << "," << R << endl;
        file << "R/r0" << "," << R/r0 << endl;
        file << "Nr" << "," << Nr << endl;
        file << "Ntheta" << "," << NTheta << endl;
        file << "Nboundary" << "," << Nboundary << endl;
        file << "Nfluid" << "," << Nfluid << endl;
        file << "Nparticles" << "," << Nparticles << endl;
        file << "Apolar" << "," << Apolar << endl;
        file << "Bpolar" << "," << Bpolar << endl;

        file << endl;

        //file << "L2normPGauss" << "," << "L2normPCubic" << "," << "L2normPWedn" << "," << "L2normdrhodtGauss" << "," << "L2normdrhodtCubic" << "," << "L2normdrhodtWedn" << endl;
        //file << L2normPGauss << "," << L2normPCubic << "," << L2normPWedn << "," << L2normdrhodtGauss << "," << L2normdrhodtCubic << "," << L2normdrhodtWedn << endl;

        file << "L2normPGauss,L2normPCubic,L2normPWedn,"
             << "L2normGGauss,L2normGCubic,L2normGWedn,"
             << "L2normGGaussInterior,L2normGCubicInterior,L2normGWednInterior,NconsistencyInterior" << endl;
        file << L2normPGauss << "," << L2normPCubic << "," << L2normPWedn << ","
             << L2normGGauss << "," << L2normGCubic << "," << L2normGWedn << ","
             << L2normGGaussInt << "," << L2normGCubicInt << "," << L2normGWednInt << ","
             << NconsistencyInterior << endl;
        file << endl;

        


        // ------------------------------------------------------------
        // Particle data
        // ------------------------------------------------------------

        file << "ID,r,theta,x,y,Type,,PGauss,PCubic,PWed,,dPGaussX,dPGaussY,,dPCubicX,dPCubicY,,dPWednX,dPWednY,,drhodtGauss,drhodtCubic,drhodtWedn" << endl;

        for (int i = 0; i < Nparticles; ++i)
        {
            string Type;

            if (i < NTheta)
            {
                Type = "boundary";
            }
            else if (i < Nboundary)
            {
                Type = "inner_boundary";
            }
            else if (i < NfluidEnd)
            {
                Type = "fluid";
            }
            else
            {
                Type = "buffer";
            }

            file << i << ","
                << r[i] << ","
                << theta[i] << ","
                << x[i] << ","
                << y[i] << ","
                << Type;
            if (i >= Nboundary && i < NfluidEnd)
            {
                file << ",,"
                    << PGauss[i] << ","
                    << PCubic[i] << ","
                    << PWedn[i] << ",,"
                    << dPGaussX[i] << ","
                    << dPGaussY[i] << ",,"
                    << dPCubicX[i] << ","
                    << dPCubicY[i] << ",,"
                    << dPWednX[i] << ","
                    << dPWednY[i] << ",,"
                    << drhodtGauss[i] << ","
                    << drhodtCubic[i] << ","
                    << drhodtWedn[i];
            }
            else
            {
                file << ",,,,,,,,,,,,,,,,";
            }

            file << endl;
        }
        file.close();

        cout << endl;
        cout << "Particle file saved to: "
            << filename
            << endl;

        if (KernelConsistencyTest && KernelConsistencyOnly)
        {
            cout << "KernelConsistencyOnly = true: skipping time integration." << endl;
            continue;
        }

        
        

// -----------------------------------------------------------------------------------------------------------------------------
// start time loop
// -----------------------------------------------------------------------------------------------------------------------------

        double t = restartTime;
        int n = restartStep;
        double nextOutputTime = restartSnapshotPath.empty()
            ? 0.0
            : (floor(t/OutputTimeInterval) + 1.0)*OutputTimeInterval;
        double nextHistoryOutputTime = restartSnapshotPath.empty()
            ? 0.0
            : (floor(t/HistoryOutputInterval) + 1.0)*HistoryOutputInterval;

        // ============================================================
        // Potential-flow LOCAL comparison
        // ============================================================

        ofstream potentialFlowLocalFile(
            foldername
            + "/PotentialFlowLocalComparison_hdp_"
            + to_string(coefh)
            + ".csv");

        potentialFlowLocalFile
            << setprecision(9);


        potentialFlowLocalFile
            << "t,"
            << "timestep,"

            << "thetaIndex,"
            << "layer,"
            << "type,"
            << "particleID,"

            << "thetaRad,"
            << "thetaDeg,"
            << "r,"
            << "x,"
            << "y,"

            // velocity SPH
            << "uSPH,"
            << "vSPH,"
            << "urSPH,"
            << "utSPH,"
            << "velocitySPH,"

            // velocity exact
            << "uExact,"
            << "vExact,"
            << "urExact,"
            << "utExact,"
            << "velocityExact,"

            // velocity error
            << "errorU,"
            << "errorV,"
            << "errorUr,"
            << "errorUt,"
            << "errorVelocityMagnitude,"
            << "absErrorVelocityMagnitude,"
            << "errorVelocityVector,"
            << "errorVelocityVectorNormalized,"

            // velocity coefficients
            << "CuSPH,"
            << "CvSPH,"
            << "CurSPH,"
            << "CutSPH,"
            << "CVelocitySPH,"

            << "CuExact,"
            << "CvExact,"
            << "CurExact,"
            << "CutExact,"
            << "CVelocityExact,"

            << "errorCu,"
            << "errorCv,"
            << "errorCur,"
            << "errorCut,"
            << "errorCVelocity,"

            // pressure
            << "pSPH,"
            << "pExact,"
            << "CpSPH,"
            << "CpExact,"
            << "errorPressure,"
            << "errorCp,"

            // wall shear
            << "tauWall,"

            // pressure force
            << "dFxPressureSPH,"
            << "dFyPressureSPH,"
            << "dFPressureSPH,"

            // viscous force
            << "dFxViscousSPH,"
            << "dFyViscousSPH,"
            << "dFViscousSPH,"

            // total SPH force
            << "dFxSPH,"
            << "dFySPH,"
            << "dFSPH,"

            // exact force
            << "dFxExact,"
            << "dFyExact,"
            << "dFExact,"

            // force errors
            << "errorFx,"
            << "errorFy,"
            << "errorForceMagnitude,"
            << "absErrorForceMagnitude,"
            << "errorForceVector,"

            // force coefficients
            << "CfxLocalSPH,"
            << "CfyLocalSPH,"
            << "CFLocalSPH,"

            << "CfxLocalExact,"
            << "CfyLocalExact,"
            << "CFLocalExact,"

            << "errorCfx,"
            << "errorCfy,"
            << "errorCF"

            << endl;

            // ============================================================
            // Potential-flow GLOBAL comparison
            // ============================================================

            ofstream potentialFlowGlobalFile(
                foldername
                + "/PotentialFlowGlobalComparison_hdp_"
                + to_string(coefh)
                + ".csv");

            potentialFlowGlobalFile
                << setprecision(17);


            potentialFlowGlobalFile
                << "t,"
                << "timestep,"

                // pressure contribution
                << "FxPressureSPH,"
                << "FyPressureSPH,"
                << "FPressureSPH,"
                << "CDPressureSPH,"
                << "CLPressureSPH,"
                << "CFPressureSPH,"

                // viscous contribution
                << "FxViscousSPH,"
                << "FyViscousSPH,"
                << "FViscousSPH,"
                << "CDViscousSPH,"
                << "CLViscousSPH,"
                << "CFViscousSPH,"

                // total SPH
                << "FxSPH,"
                << "FySPH,"
                << "FSPH,"
                << "CDSPH,"
                << "CLSPH,"
                << "CFSPH,"

                // exact
                << "FxExact,"
                << "FyExact,"
                << "FExact,"
                << "CDExact,"
                << "CLExact,"
                << "CFExact,"

                // errors
                << "errorFx,"
                << "errorFy,"
                << "errorF,"
                << "errorCD,"
                << "errorCL,"
                << "errorCF"

                << endl;

        ofstream kineticEnergyFile(foldername + "/KineticEnergy.csv");
        kineticEnergyFile << setprecision(17) << "t,KE" << endl;
       
        while (t < Totaltime)
        {
            const bool historyNow =
                t >= nextHistoryOutputTime - 1e-12;
            const bool outputNow = t >= nextOutputTime - 1e-12;


// -----------------------------------------------------------------------------------------------------------------------------
// mDBC Interpolation at n
// -----------------------------------------------------------------------------------------------------------------------------
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic,64)
            #endif
            for (int i = 0; i < Nboundary; ++i)
            {
                double rhoBoundary;

                interpolateMDBC(
                    i,
                    Nboundary,
                    NfluidEnd,
                    NTheta,
                    mdbcNeighbours,

                    x,
                    y,
                    rho,

                    xghost,
                    yghost,

                    Vi,
                    hp,

                    kernel,

                    rhoghost[i],
                    drhoghostX[i],
                    drhoghostY[i],
                    rhoBoundary);

                rho[i] = rhoBoundary;

                //applyCylinderFreeSlip(i, NTheta, Nboundary, theta, u, v);

                applyCylinderBoundary(i, NTheta, Nboundary, theta, u, v);
            }

            applyRiemannBufferBoundary(
                u,
                v,
                rho,
                x,
                y,
                Vi,
                hp,
                theta,
                NTheta,
                Nboundary,
                NfluidEnd,
                Nr,
                NrTotal,
                kernel, riemannNeighbours);




// -----------------------------------------------------------------------------------------------------------------------------
// Compute Pressure and Force at n
// -----------------------------------------------------------------------------------------------------------------------------        
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static)
            #endif
            for (int i = 0; i < Nparticles; i++)
            {
                pressure[i] = B*(pow(rho[i]/rho0,gammaEOS)-1.0);
            }

            if (historyNow)
            PotentialFlowComparison(
                t,
                n,

                r,
                theta,
                x,
                y,

                u,
                v,
                pressure,

                NTheta,
                Nboundary,

                r0,
                dTheta0,
                rho0,
                inletVelocity,
                Dcylinder,

                potentialFlowLocalFile,
                potentialFlowGlobalFile);


// -----------------------------------------------------------------------------------------------------------------------------
// Compute Kinetic Energy
// -----------------------------------------------------------------------------------------------------------------------------
            double KE = 0.0;
            if (historyNow || outputNow)
            {
                for (int i = Nboundary; i < NfluidEnd; i++)
                {
                    KE += 0.5*rho[i]*Vi[i]*((u[i]*u[i])+(v[i]*v[i]));
                }
            }
            if (historyNow)
            {
                kineticEnergyFile << t << "," << KE << endl;
                nextHistoryOutputTime += HistoryOutputInterval;
            }

// -----------------------------------------------------------------------------------------------------------------------------
// Compute Vorticity
// -----------------------------------------------------------------------------------------------------------------------------
            if (outputNow)
            {
                #ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic,64)
                #endif
                for (int i = Nboundary;
                i < NfluidEnd;
                ++i)
            {
                vorticity[i] = 0.0;

                for (int j : neighbours[i])
                {
                    double rx = x[i]-x[j];
                    double ry = y[i]-y[j];

                    double r2 =
                        rx*rx + ry*ry;

                    if (r2 < 1.0e-14)
                    {
                        continue;
                    }

                    if (useCompactKernel &&
                        r2 > 4.0*hp[i]*hp[i])
                    {
                        continue;
                    }

                    double distance =
                        sqrt(r2);

                    double q =
                        distance/hp[i];

                    if (useGaussianKernel && q > 3.0)
                    {
                        continue;
                    }

                    double dirX =
                        rx/distance;

                    double dirY =
                        ry/distance;

                    KernelResult result;

                    if (useGaussianKernel)
                        result =
                            gaussian(q,hp[i],dirX,dirY);

                    else if (useCubicKernel)
                        result =
                            cubicSpline(q,hp[i],dirX,dirY);

                    else
                        result =
                            Wendland(q,hp[i],dirX,dirY);


                    double du =
                        u[j]-u[i];

                    double dv =
                        v[j]-v[i];

                    vorticity[i] +=
                        Vi[j]*
                        (
                            dv*result.dWeightX
                            -
                            du*result.dWeightY
                        );
                }
            }
            }
            


// -----------------------------------------------------------------------------------------------------------------------------
// Fluid Continuity and Momentum at n
// -----------------------------------------------------------------------------------------------------------------------------
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic,64)
            #endif
            for (int i = Nboundary; i < NfluidEnd; i++)
            {
                //cummulative should be initialised with zero for each particle

                drhodt[i] = 0.0;
                dudt[i] = 0.0;
                dvdt[i] = 0.0;               

                for (const CachedPair& pair : pairCache[i])
                {
                    accumulateInteraction(i, pair,
                        u, v, rho, pressure, Vi[pair.j],
                        drhodt[i], dudt[i], dvdt[i]);
                }

                   
            }


            //Calculate Dt
            double dt = CFL*calculateDt(
                Nboundary,
                Nparticles,
                NfluidEnd,
                x,
                y,
                u,
                v,
                rho,
                pressure,
                dudt,
                dvdt,
                hp,
                c0,
                viscosity,
                kernel,
                neighbours);
            
                if (!isfinite(dt) || dt <= 0.0)
                {
                    cout << "Invalid timestep at t = " << t << endl;
                    return 1;
                }

                if (dt < dtMin)
                {
                    int worst = -1;
                    double maxAcc = 0.0;

                    for (int i = Nboundary;
                        i < NfluidEnd;
                        ++i)
                    {
                        double acc =
                            sqrt(
                                dudt[i]*dudt[i]
                                + dvdt[i]*dvdt[i]
                            );

                        if (acc > maxAcc)
                        {
                            maxAcc = acc;
                            worst = i;
                        }
                    }

                    cout << scientific;

                    cout
                        << "\nTimestep collapse\n"
                        << "t = " << t << "\n"
                        << "dt = " << dt << "\n"
                        << "worst particle = "
                        << worst << "\n"
                        << "r = " << r[worst] << "\n"
                        << "theta = "
                        << theta[worst] << "\n"
                        << "x = " << x[worst] << "\n"
                        << "y = " << y[worst] << "\n"
                        << "u = " << u[worst] << "\n"
                        << "v = " << v[worst] << "\n"
                        << "rho = " << rho[worst] << "\n"
                        << "p = "
                        << pressure[worst] << "\n"
                        << "dudt = "
                        << dudt[worst] << "\n"
                        << "dvdt = "
                        << dvdt[worst] << "\n"
                        << "|a| = "
                        << maxAcc
                        << endl;

                    return 1;
                }


            dt = min(dt, dtMax);
            dt = min(dt, Totaltime - t);

// -----------------------------------------------------------------------------------------------------------------------------
// Compute error
// -----------------------------------------------------------------------------------------------------------------------------
            double L2drhodt = 0.0;
            double L2pressure = 0.0;
            double L2u = 0.0;
            double L2v = 0.0;
            double L2rho = 0.0;  
            double L2velocity = 0.0;                        

            if (outputNow)
            {
                for (int i = Nboundary; i < NfluidEnd; i++)
                {
                    double ri = r[i];
                    double th = theta[i];

                    double ct = cos(th);
                    double st = sin(th);

                    double beta =
                        th - flowAngle;

                    double a2r2 =
                        (r0*r0)/(ri*ri);

                    double urexact =
                        inletVelocity
                        *(1.0 - a2r2)
                        *cos(beta);

                    double utexact =
                        -inletVelocity
                        *(1.0 + a2r2)
                        *sin(beta);

                    double uexact =
                        urexact*ct
                        - utexact*st;

                    double vexact =
                        urexact*st
                        + utexact*ct;

                    double erho =
                        (rho[i]-rho0)/rho0;

                    double eu =
                        (u[i]-uexact)/inletVelocity;

                    double ev =
                        (v[i]-vexact)/inletVelocity;

                    double evel2 =
                        (
                            (u[i]-uexact)*(u[i]-uexact)
                            +
                            (v[i]-vexact)*(v[i]-vexact)
                        )
                        /(inletVelocity*inletVelocity);

                    L2rho += erho*erho;
                    L2u += eu*eu;
                    L2v += ev*ev;
                    L2velocity += evel2;
                }
            }



 
            double L2normdrhodt = sqrt(L2drhodt/(Nfluid));
            double L2normpressure = sqrt(L2pressure/Nfluid);
            double L2norm_u = sqrt(L2u/(Nfluid));
            double L2norm_v = sqrt(L2v/(Nfluid));
            double L2norm_rho = sqrt(L2rho/(Nfluid));
            double L2norm_velocity = sqrt(L2velocity/Nfluid);




// -----------------------------------------------------------------------------------------------------------------------------
// Write output
// -----------------------------------------------------------------------------------------------------------------------------            
            if (outputNow)
            {
                cout << "t : " << t << endl;
                string filename = foldername + "/EWCSPH_hdp_" + to_string(coefh) + "_t_" + to_string(t) + ".csv";

                ofstream file(filename);
                file << setprecision(17);
                file << "h/dp :" << "," << coefh << endl;
                file << "L2norm Velocity" << ","<< "L2norm ux" << ","<< "L2norm vy" << ","<< "L2norm rho" << "," << "KE" << "," << "dr0" << ","  << "Nfluid" << endl;
                file << L2norm_velocity << ","<< L2norm_u << ","<< L2norm_v << ","<< L2norm_rho << "," << KE << "," << dr0 << "," << Nfluid <<endl;
                file << endl;
                file << "t" << "," << t << endl;
                file << "ID"<< ","<< "x"<< "," << "y" << ","<< ","<<"rho"<< "," << "drhodt" << "," << "pressure"<< "," << "," << "u" << "," << "v" << "," << "velocity" << "," << "," << "dudt" << "," << "dvdt" <<","<< "vorticity" <<"," << "type" << endl;
                for (int i = 0; i < Nparticles; ++i)
                {
                    if (i < NTheta)
                    {
                        type = "boundary";
                    }
                    else if (i < Nboundary)
                    {
                        type = "inner_boundary";
                    }
                    else if (i < NfluidEnd)
                    {
                        type = "fluid";
                    }
                    else
                    {
                        type = "buffer";
                    }
                        file << i << "," << x[i] << "," << y[i] << "," << "," << rho[i] << "," << drhodt[i] << "," << pressure[i] << "," << "," << u[i] << "," << v[i] << "," << sqrt(u[i]*u[i] + v[i]*v[i]) << "," << "," << dudt[i] << "," << dvdt[i] << ","<< ((i >= Nboundary && i < NfluidEnd)? vorticity[i]: 0.0) << "," << type << endl;
                }
           
                file.close();
                
                nextOutputTime += OutputTimeInterval;
            }

// -----------------------------------------------------------------------------------------------------------------------------
// Compute Time integration predictor for fluid to n+1/2
// -----------------------------------------------------------------------------------------------------------------------------
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static)
            #endif
            for (int i = Nboundary;i < NfluidEnd;i++)
            {
                rhohalf[i] =
                    rho[i] + drhodt[i]*dt/2.0;

                uhalf[i] =
                    u[i] + dudt[i]*dt/2.0;

                vhalf[i] =
                    v[i] + dvdt[i]*dt/2.0;

                xhalf[i] = x[i];
                yhalf[i] = y[i];
            }

            for (int i = NfluidEnd;i < Nparticles;++i)
            {
                xhalf[i] = x[i];
                yhalf[i] = y[i];
            }

// -----------------------------------------------------------------------------------------------------------------------------
// Compute Time integration predictor for boundary to n+1/2
// -----------------------------------------------------------------------------------------------------------------------------
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static)
            #endif
            for (int i = 0; i < Nboundary; i++)
            {

                xhalf[i] = x[i];
                yhalf[i] = y[i];


                double rhoBoundary;

                interpolateMDBC(
                    i,
                    Nboundary,
                    NfluidEnd,
                    NTheta,
                    mdbcNeighbours,

                    xhalf,
                    yhalf,
                    rhohalf,

                    xghost,
                    yghost,

                    Vi,
                    hp,

                    kernel,

                    rhoghost[i],
                    drhoghostX[i],
                    drhoghostY[i],
                    rhoBoundary);

                rhohalf[i] = rhoBoundary;

                //applyCylinderFreeSlip(i, NTheta, Nboundary, theta, uhalf, vhalf);

                applyCylinderBoundary(i, NTheta, Nboundary, theta, uhalf, vhalf);
            }

            applyRiemannBufferBoundary(
                uhalf,
                vhalf,
                rhohalf,
                xhalf,
                yhalf,
                Vi,
                hp,
                theta,
                NTheta,
                Nboundary,
                NfluidEnd,
                Nr,
                NrTotal,
                kernel, riemannNeighbours);



// -----------------------------------------------------------------------------------------------------------------------------
// Compute Pressure at n+1/2
// -----------------------------------------------------------------------------------------------------------------------------        
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static)
            #endif
            for (int i = 0; i < Nparticles; i++)
            {
                pressurehalf[i] = B*(pow(rhohalf[i]/rho0,gammaEOS)-1.0);
            }

// -----------------------------------------------------------------------------------------------------------------------------
// Fluid Continuity and Momentum at n+1/2
// -----------------------------------------------------------------------------------------------------------------------------
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic,64)
            #endif
            for (int i = Nboundary; i < NfluidEnd; i++)
            {
                //cummulative should be initialised with zero for each particle

                drhodthalf[i] = 0.0;
                dudthalf[i] = 0.0;
                dvdthalf[i] = 0.0;               

                for (const CachedPair& pair : pairCache[i])
                {
                    accumulateInteraction(i, pair,
                        uhalf, vhalf, rhohalf, pressurehalf, Vi[pair.j],
                        drhodthalf[i], dudthalf[i], dvdthalf[i]);
                }
            }

/*            
// -----------------------------------------------------------------------------------------------------------------------------
// Compute Time integration corrector for fluid to n+1/2
// -----------------------------------------------------------------------------------------------------------------------------

            for (int i = Nboundary; i < NfluidEnd; i++)
            {
                rhohalf[i] = rho[i]+drhodthalf[i]*dt/2;
                uhalf[i] = u[i]+dudthalf[i]*dt/2;
                vhalf[i] = v[i]+(dvdthalf[i])*dt/2;
                xhalf[i] = x[i];
                yhalf[i] = y[i];
            }

            for (int i = NfluidEnd;i < Nparticles;++i)
            {
                xhalf[i] = x[i];
                yhalf[i] = y[i];
            }



// -----------------------------------------------------------------------------------------------------------------------------
// Compute Time integration corrector for boundary to n+1/2
// -----------------------------------------------------------------------------------------------------------------------------

            for (int i = 0; i < Nboundary; ++i)
            {
                xhalf[i] = x[i];
                yhalf[i] = y[i];

                double rhoBoundary;

                interpolateMDBC(
                    i,
                    Nboundary,
                    NfluidEnd,
                    NTheta,

                    xhalf,
                    yhalf,
                    rhohalf,

                    xghost,
                    yghost,

                    Vi,
                    hp,

                    kernel,

                    rhoghost[i],
                    drhoghostX[i],
                    drhoghostY[i],
                    rhoBoundary);

                rhohalf[i] = rhoBoundary;

                // applyCylinderFreeSlip(i, NTheta, Nboundary, theta, uhalf, vhalf);

                applyCylinderBoundary(i, NTheta, Nboundary, theta, uhalf, vhalf);
            }

            applyRiemannBufferBoundary(
                uhalf,
                vhalf,
                rhohalf,
                xhalf,
                yhalf,
                Vi,
                hp,
                theta,
                NTheta,
                Nboundary,
                NfluidEnd,
                Nr,
                NrTotal,
                kernel);

            updateCylinderSupport(
                NTheta,
                Nboundary,
                NsupportStart,
                NsupportLayers,
                theta,
                uhalf,
                vhalf,
                rhohalf);
*/

// -----------------------------------------------------------------------------------------------------------------------------
// Compute Time integration corrector for fluid to n+1/2
// -----------------------------------------------------------------------------------------------------------------------------
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic,64)
            #endif
            for (int i = Nboundary; i < NfluidEnd; i++)
            {
                rhonew[i] = rho[i]+drhodthalf[i]*dt;
                unew[i] = u[i]+dudthalf[i]*dt;
                vnew[i] = v[i]+(dvdthalf[i])*dt;
                xnew[i] = x[i];
                ynew[i] = y[i];
            }

            for (int i = NfluidEnd;i < Nparticles;++i)
            {
                xnew[i] = x[i];
                ynew[i] = y[i];
            }



// -----------------------------------------------------------------------------------------------------------------------------
// Compute Time integration corrector for boundary to n+1
// -----------------------------------------------------------------------------------------------------------------------------
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic,64)
            #endif
            for (int i = 0; i < Nboundary; ++i)
            {
                xnew[i] = xhalf[i];
                ynew[i] = yhalf[i];

                double rhoBoundary;

                interpolateMDBC(
                    i,
                    Nboundary,
                    NfluidEnd,
                    NTheta,
                    mdbcNeighbours,

                    xnew,
                    ynew,
                    rhonew,

                    xghost,
                    yghost,

                    Vi,
                    hp,

                    kernel,

                    rhoghost[i],
                    drhoghostX[i],
                    drhoghostY[i],
                    rhoBoundary);

                rhonew[i] = rhoBoundary;

                //applyCylinderFreeSlip(i, NTheta, Nboundary, theta, unew, vnew);

                applyCylinderBoundary(i, NTheta, Nboundary, theta, unew, vnew);
            }

            applyRiemannBufferBoundary(
                unew,
                vnew,
                rhonew,
                xnew,
                ynew,
                Vi,
                hp,
                theta,
                NTheta,
                Nboundary,
                NfluidEnd,
                Nr,
                NrTotal,
                kernel, riemannNeighbours);

            /*updateCylinderSupport(
                NTheta,
                Nboundary,
                NsupportStart,
                NsupportLayers,
                theta,
                unew,
                vnew,
                rhonew);*/
 
                

/*
// -----------------------------------------------------------------------------------------------------------------------------
// Compute Time integration to n+1
// -----------------------------------------------------------------------------------------------------------------------------



// For Fluid          
            for (int i = Nboundary; i < NfluidEnd; i++)
            {
                rhonew[i] = 2*rhohalf[i]-rho[i];
                unew[i] = 2*uhalf[i]-u[i];
                vnew[i] = 2*vhalf[i]-v[i];
                xnew[i] = xhalf[i];
                ynew[i] = yhalf[i];
            }

            for (int i = NfluidEnd;i < Nparticles; ++i)
            {
                xnew[i] = x[i];
                ynew[i] = y[i];
            }


// For Boundary
            for (int i = 0; i < Nboundary; i++)
            {
                
                // No-slip Cylinder
                unew[i] = 0.0;
                vnew[i] = 0.0;

                applyCylinderBoundary(i, NTheta, Nboundary, theta, unew, vnew);
                xnew[i] = xhalf[i];
                ynew[i] = yhalf[i];

                double rhoBoundary;

                interpolateMDBC(
                    i,
                    Nboundary,
                    NfluidEnd,
                    NTheta,

                    xnew,
                    ynew,
                    rhonew,

                    xghost,
                    yghost,

                    Vi,
                    hp,

                    kernel,

                    rhoghost[i],
                    drhoghostX[i],
                    drhoghostY[i],
                    rhoBoundary);

                rhonew[i] = rhoBoundary;


            }

            applyRiemannBufferBoundary(
                unew,
                vnew,
                rhonew,
                xnew,
                ynew,
                Vi,
                hp,
                theta,
                NTheta,
                Nboundary,
                NfluidEnd,
                Nr,
                NrTotal,
                kernel);

            updateCylinderSupport(
                NTheta,
                Nboundary,
                NsupportStart,
                NsupportLayers,
                theta,
                unew,
                vnew,
                rhonew);



*/
           
// -----------------------------------------------------------------------------------------------------------------------------
// next loop for all particles
// -----------------------------------------------------------------------------------------------------------------------------
            
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static)
            #endif
            for (int i = 0; i < Nparticles; i++)
            {
                x[i] = xnew[i];
                y[i] = ynew[i];
                u[i] = unew[i];
                v[i] = vnew[i];
                rho[i] = rhonew[i];

                
                
            }                
                   
 
        t += dt;
        n++;
        
        }
        
        potentialFlowLocalFile.close();
        potentialFlowGlobalFile.close();
        kineticEnergyFile.close();


    }
    

    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end - start;
    cout << endl;
    cout << "==============================" << endl;
    cout << "Total simulation time = "
        << elapsed.count()
        << " seconds" << endl;
    cout << "==============================" << endl;

}
