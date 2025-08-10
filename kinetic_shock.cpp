/***********************************************************
 * @auther: Yajun ZHU (朱亚军)
 * @email:  yajun_zhu@163.com 
 **********************************************************/

#include <cmath>
#include <iostream>
#include <vector>
#include <iomanip>
#include <fstream>
#include <sstream>

//========================
//  Global Setting
//========================

// physical space
const int g_xnum = 200;
const double g_xlength = 1.0;

// velocity space
const int g_vnum = 600;
const double g_vmax = 15.0;

// gas property
const double g_kdof = 2.0;
const double g_pr = 0.67;

// left state
const double g_density_l = 1.0;
const double g_velocity_l = 4.5643546458672555;
const double g_lambda_l = 1.0;
// right state
const double g_density_r = 3.5714285714515306;
const double g_velocity_r = 1.278019300834616;
const double g_lambda_r = 1.0 / 8.68;

// Knudsen number
const double g_knudsen = 0.02;
const double g_density_ref = 1.0;
const double g_lambda_ref = 1.0;
const double g_omega = 0.81;
const double g_beta = 3.2;

// Evolution
const int g_end_steps = 20000;
const int g_output_steps = 10000;
const double g_residual = 5.0E-6;

// Collision Model
const bool is_dvm = false;     // set as true if considering fully free transport case
const bool is_maxwell = false; // set as true for BGK model
const bool is_vel_dep = true;  // use velocity-dependent collision or not
const bool is_sample_slope = false; // include spatial derivative term in updating collisional particles

class Gas
{
    double m_kdof;  // internal dof
    double m_omega; // temperature index
    double m_pr;    // prandtl number
    double m_aux;   // aux value for tau calculation
public:
    Gas(const double kdof, const double omega, const double pr) : m_kdof(kdof), m_omega(omega), m_pr(pr)
    {
        m_aux = g_density_ref * g_knudsen * sqrt(M_PI / g_lambda_ref) * std::pow(g_lambda_ref, omega) * 2.0 / g_beta;

        std::cout << "Gas Propery   :  kdof = " << m_kdof << std::endl;
        std::cout << "                omega = " << m_omega << std::endl;
        std::cout << "                   Pr = " << m_pr << std::endl;
        std::cout << "----------------------------------------" << std::endl;
    }

    double computeTau(const double density, const double lambda)
    {
        return m_aux * std::pow(lambda, 1 - m_omega) / density;
    }

    void computeConservedValue(const double pp[], double ww[]) const
    {
        ww[0] = pp[0];
        ww[1] = pp[0] * pp[1];
        ww[2] = pp[0] * 0.5 * (pp[1] * pp[1] + 0.5 * (m_kdof + 1) / pp[2]);
    }
    void computePrimitiveValue(const double ww[], double pp[]) const
    {
        pp[0] = ww[0];
        pp[1] = ww[1] / pp[0];
        pp[2] = 0.5 * (m_kdof + 1) * ww[0] * ww[0] / (ww[2] * ww[0] * 2.0 - ww[1] * ww[1]);
    }
    inline double getKdof() const { return m_kdof; }
    inline double getPr() const { return m_pr; }
    void getMicroslope(const double pp[], const double bb[], double aa[])
    {
        const double dof = m_kdof + 1;
        const double dens = pp[0];
        const double u = pp[1];
        const double lmd = pp[2];

        const double two_lmd = 2.0 * lmd;
        const double cc = u * u + dof / two_lmd;

        double r2 = 2.0 * bb[2] - cc * bb[0];
        double r1 = bb[1] - u * bb[0];
        double a2 = two_lmd * two_lmd * (r2 - 2.0 * u * r1);
        a2 = a2 / dof;
        double a1 = two_lmd * r1 - u * a2;
        double a0 = bb[0] - u * a1 - 0.5 * a2 * cc;

        double one_over_dens = 1.0 / dens;
        aa[0] = a0 * one_over_dens;
        aa[1] = a1 * one_over_dens;
        aa[2] = a2 * one_over_dens * 0.5;
        return;
    }
    void getMomentXi(const double lmd, double moment[])
    {
        moment[0] = 1.0;
        moment[1] = 0.5 * m_kdof / lmd;
        moment[2] = 0.25 * m_kdof * (m_kdof + 2.0) / (lmd * lmd);
        return;
    }
    void getMomentPositive(const double vel, const double lmd, const int dms, double moment[])
    {
        const double u_sqrt_lmd = vel * sqrt(lmd);
        const double u2_lmd = u_sqrt_lmd * u_sqrt_lmd;
        moment[0] = 0.5 * erfc(-u_sqrt_lmd);
        moment[1] = vel * moment[0] + 0.5 * exp(-u2_lmd) / sqrt(M_PI * lmd);
        const double half_lmd = 0.5 / lmd;
        for (int i = 2; i <= dms; i++)
        {
            moment[i] = vel * moment[i - 1] + (i - 1.0) * moment[i - 2] * half_lmd;
        }
        return;
    }
    void getMomentNegative(const double vel, const double lmd, const int dms, double moment[])
    {
        const double u_sqrt_lmd = vel * sqrt(lmd);
        const double u2_lmd = u_sqrt_lmd * u_sqrt_lmd;
        moment[0] = 0.5 * erfc(u_sqrt_lmd);
        moment[1] = vel * moment[0] - 0.5 * exp(-u2_lmd) / sqrt(M_PI * lmd);
        const double half_lmd = 0.5 / lmd;
        for (int i = 2; i <= dms; i++)
        {
            moment[i] = vel * moment[i - 1] + (i - 1.0) * moment[i - 2] * half_lmd;
        }
        return;
    }
    void getMomentComplete(const double vel, const double lmd, const int dms, double moment[])
    {
        moment[0] = 1.0;
        moment[1] = vel;
        const double half_lmd = 0.5 / lmd;
        for (int i = 2; i <= dms; i++)
        {
            moment[i] = vel * moment[i - 1] + (i - 1.0) * moment[i - 2] * half_lmd;
        }
        return;
    }
    void getMomentPsi(const double mom_u[], const double mom_x[], const int nu, const int nx, double *moment)
    {
        moment[0] = mom_u[nu] * mom_x[nx];
        moment[1] = mom_u[nu + 1] * mom_x[nx];
        moment[2] = (mom_u[nu + 2] * mom_x[nx] + mom_u[nu] * mom_x[nx + 1]) * 0.5;
        return;
    }
    void getMomentSlopePsi(const double mom_u[], const double mom_x[], const double a[], const int nu, const int nx, double moment[])
    {
        double mt[4][3];
        getMomentPsi(mom_u, mom_x, nu, nx, mt[0]);
        getMomentPsi(mom_u, mom_x, nu + 1, nx, mt[1]);
        getMomentPsi(mom_u, mom_x, nu + 2, nx, mt[2]);
        getMomentPsi(mom_u, mom_x, nu, nx + 1, mt[3]);
        for (int mvi = 0; mvi < 3; mvi++)
        {
            moment[mvi] = a[0] * mt[0][mvi] + a[1] * mt[1][mvi] + a[2] * (mt[2][mvi] + mt[3][mvi]);
        }
        return;
    }
};

class Mesh
{
    int m_ncells;
    double m_length;
    double m_dx;
    double m_x_start;

public:
    Mesh(const int num, const double length) : m_ncells(num), m_length(length), m_x_start(0.0)
    {
        m_dx = length / (num - 2); // consider two ghost cells
        std::cout << "Physical Space : xnum   = " << m_ncells << std::endl;
        std::cout << "                 length = " << m_length << std::endl;
        std::cout << "                 dx     = " << m_dx << std::endl;
        std::cout << "----------------------------------------" << std::endl;
    }
    void setLeftPosition(const double x0)
    {
        m_x_start = x0;
        std::cout << "Physical Space : [" << m_x_start << ", " << m_x_start + m_length << "]" << std::endl;
        std::cout << "----------------------------------------" << std::endl;
    }
    inline int numberCells() const { return m_ncells; }
    inline double cellSize() const { return m_dx; }
    inline double domainLength() const { return m_length; }
    inline double leftPosition() const { return m_x_start; }
    inline double cellCenter(const int ci) { return m_x_start + (ci - 0.5) * m_dx; }
};

class VSpace
{
    size_t m_vnum;
    double m_vmax;
    double m_dv;
    std::vector<double> m_vv;
    std::vector<double> m_ff;
    std::vector<double> m_hh;
    std::vector<double> m_tau_scale;

public:
    VSpace(const int num, const double vmax)
    {
        m_vnum = num + (num % 2);
        m_vmax = vmax;
        m_dv = vmax * 2.0 / m_vnum;
        m_vv.resize(m_vnum);
        m_ff.resize(m_vnum);
        m_hh.resize(m_vnum);
        m_tau_scale.resize(m_vnum);
        for (size_t i = 0; i < m_vnum; i++)
        {
            m_vv[i] = (i + 0.5) * m_dv - vmax;
        }
        std::cout << "Velocity Space : vnum = " << m_vnum << std::endl;
        std::cout << "                 vmax = " << m_vmax << std::endl;
        std::cout << "                 dv   = " << m_dv << std::endl;
        std::cout << "----------------------------------------" << std::endl;
    }
    inline size_t getVelocityNumber() { return m_vnum; }
    inline double getVelocityPoint(const size_t vi) { return m_vv[vi]; }
    inline double getVelocityWeight() { return m_dv; }
    inline const std::vector<double> &getDensityEquilibrium() { return m_ff; }
    inline const std::vector<double> &getEnergyEquilibrium() { return m_hh; }
    inline double getTauScale(const size_t vi)
    {
        if (is_vel_dep)
        {
            return m_tau_scale[vi];
        }
        else
        {
            return 1.0;
        }
    }

    void computeMaxwell(const double kdof, const double pp[], std::vector<double> &ff, std::vector<double> &hh)
    {
        const double coef_f = pp[0] * sqrt(pp[2] / M_PI);
        const double coef_h = coef_f * kdof * 0.5 / pp[2];
        for (size_t i = 0; i < m_vnum; i++)
        {
            const double c = m_vv[i] - pp[1];
            const double ex = exp(-pp[2] * c * c);
            ff[i] = coef_f * ex;
            hh[i] = coef_h * ex;
        }
    }
    void computeMaxwell(const double kdof, const double pp[])
    {
        computeMaxwell(kdof, pp, m_ff, m_hh);
    }
    void sumMoments(const std::vector<double> &ff, const std::vector<double> &hh, double ww[])
    {
        ww[0] = 0.0;
        ww[1] = 0.0;
        ww[2] = 0.0;
        for (size_t i = 0; i < m_vnum; i++)
        {
            const double u = m_vv[i];
            ww[0] += ff[i];
            ww[1] += ff[i] * u;
            ww[2] += ff[i] * u * u + hh[i];
        }
        ww[0] *= m_dv;
        ww[1] *= m_dv;
        ww[2] *= (m_dv * 0.5);
    }
    void sumMoments(double ww[])
    {
        sumMoments(m_ff, m_hh, ww);
    }
    double sumHeatflux(const std::vector<double> &ff, const std::vector<double> &hh, const double ux)
    {
        double qx = 0.0;
        for (size_t i = 0; i < m_vnum; i++)
        {
            const double cx = m_vv[i] - ux;
            qx += cx * (ff[i] * cx * cx + hh[i]);
        }
        qx *= (m_dv * 0.5);
        return qx;
    }
    double sumHeatflux(const double ux)
    {
        return sumHeatflux(m_ff, m_hh, ux);
    }
    void computeShakhov(const double kdof, const double Pr, const double qx, const double pp[], std::vector<double> &ff, std::vector<double> &hh)
    {
        const double coef_qx = 4.0 * (1.0 - Pr) * pp[2] * pp[2] * qx / ((3.0 + kdof) * pp[0]);
        const double coef_cc = 2.0 * pp[2];

        const double coef_f = pp[0] * sqrt(pp[2] / M_PI);
        const double coef_h = coef_f * kdof * 0.5 / pp[2];
        for (size_t i = 0; i < m_vnum; i++)
        {
            const double c = m_vv[i] - pp[1];
            const double cc = c * c;
            const double ex = exp(-pp[2] * cc);
            const double cq = coef_qx * c;
            ff[i] = coef_f * ex * (1.0 + cq * (coef_cc * cc - 3.0));
            hh[i] = coef_h * ex * (1.0 + cq * (coef_cc * cc - 1.0));
        }
    }
    void computeShakhov(const double kdof, const double Pr, const double qx, const double pp[])
    {
        computeShakhov(kdof, Pr, qx, pp, m_ff, m_hh);
    }
    void computeVelocityDependentTau(const double ux, const double lambda)
    {
        if (is_vel_dep)
        {
            const double tmp = sqrt(2.0 * lambda);
            for (size_t i = 0; i < m_vnum; i++)
            {
                const double c = std::max(tmp * std::abs(m_vv[i] - ux), 1.0E-20);
                if (c < 5.0)
                {
                    m_tau_scale[i] = 1.0;
                }
                else
                {
                    m_tau_scale[i] = 1.0 / (1.0 + 0.1 * c);
                }
            }
        }
    }
    void computeUpdatedEquilibrium(const double kdof, const double Pr, const double qx, const double pp[], const double tau, const double dt, const double aa[])
    {
        const double coef_qx = 4.0 * (1.0 - Pr) * pp[2] * pp[2] * qx / ((3.0 + kdof) * pp[0]);
        const double coef_cc = 2.0 * pp[2];
        const double coef_tau = tau * (1 - tau * (1 - exp(-dt / tau)) / dt);

        const double coef_f = pp[0] * sqrt(pp[2] / M_PI);
        const double coef_h = coef_f * kdof * 0.5 / pp[2];
        const double coef_a = aa[2] * 0.25 * kdof * (kdof + 2.0) / (pp[2] * pp[2]);
        for (size_t i = 0; i < m_vnum; i++)
        {
            const double c = m_vv[i] - pp[1];
            const double cc = c * c;
            const double ex = exp(-pp[2] * cc);
            const double cq = coef_qx * c;
            const double v = m_vv[i];
            const double vv = v * v;
            const double au = aa[0] + aa[1] * v + aa[2] * vv;
            const double feq = coef_f * ex;
            const double heq = coef_h * ex;
            const double utau = v * coef_tau;
            m_ff[i] = feq * (1.0 + cq * (coef_cc * cc - 3.0)) - utau * (feq * au + aa[2] * heq);
            m_hh[i] = heq * (1.0 + cq * (coef_cc * cc - 1.0)) - utau * (heq * au + coef_a * feq);
        }
    }
};

struct Cell
{
    double m_ww[3];
    double m_wx[3];
    double m_dw[3];
    double m_heatflux;
    std::vector<double> m_ff;
    std::vector<double> m_hh;
    std::vector<double> m_df;
    std::vector<double> m_dh;
    Cell(const int vnum) : m_ff(vnum),
                           m_hh(vnum),
                           m_df(vnum),
                           m_dh(vnum)
    {
        m_wx[0] = 0.0;
        m_wx[1] = 0.0;
        m_wx[2] = 0.0;
        m_heatflux = 0.0;
    }

    void setDeltaZero()
    {
        m_dw[0] = 0.0;
        m_dw[1] = 0.0;
        m_dw[2] = 0.0;
        std::fill(m_df.begin(), m_df.end(), 0.0);
        std::fill(m_dh.begin(), m_dh.end(), 0.0);
    }
};

struct Face
{
    double m_tau;
    double m_accum_wl[3];
    double m_accum_wr[3];

    double m_flux_fl[3];
    double m_flux_fr[3];

    double m_flux_g0[3];
    void setZero()
    {
        for (int i = 0; i < 3; i++)
        {
            m_accum_wl[i] = 0.0;
            m_accum_wr[i] = 0.0;
            m_flux_fl[i] = 0.0;
            m_flux_fr[i] = 0.0;
            m_flux_g0[i] = 0.0;
        }
    }
};

class Solver
{
    Gas m_gas;
    VSpace m_vs;
    Mesh m_mesh;
    double m_residual[3];
    std::vector<Cell> m_cells;
    std::vector<Face> m_faces;
    std::vector<size_t> m_output;

private:
    double vanLeer(const double wn, const double wc, const double wp, const double dx)
    {
        const double sn = wc - wn;
        const double sp = wp - wc;
        const double snp = sn * sp;
        if (snp > 0.0)
        {
            return 2.0 * snp / ((sn + sp) * dx);
        }
        else
        {
            return 0.0;
        }
    }
    void transportCoefficients(const double dt, const double tau, double coef[])
    {
        if (is_dvm)
        {
            coef[0] = dt;
            coef[1] = -dt * dt * 0.5;
        }
        else
        {
            const double exp_term = exp(-dt / tau);
            coef[0] = tau * (1.0 - exp_term);
            coef[1] = -tau * (tau * (1 - exp_term) - dt * exp_term);
        }
        return;
    }
    void collisionCoefficients(const double dt, const double tau, double coef[])
    {
        if (is_dvm)
        {
            coef[0] = 0.0;
            coef[1] = 0.0;
            coef[2] = 0.0;
        }
        else
        {
            const double rr = dt / tau;
            if (rr < 1.0E-3)
            {
                double tmp_a = rr * (rr * (rr * (rr * (rr * (7.0 - rr) - 42.0) + 210.0) - 840.0) + 2520.0) / 5040.0;
                double tmp_b = rr * (rr * (rr * (rr * (rr * (3.0 * rr - 20.0) + 112.0) - 504.0) + 1680.0) - 3360.0) / 20160.0;
                double tmp_c = rr * (rr * (rr * (rr * (rr * (8.0 - rr) - 56.0) + 336.0) - 1680.0) + 6720.0) / 40320.0;
                coef[0] = tmp_a * dt;
                coef[1] = tmp_b * dt * dt;
                coef[2] = tmp_c * dt * dt;
            }
            else
            {
                const double exp_term = exp(-rr);
                coef[0] = dt - tau * (1.0 - exp_term);
                coef[1] = tau * (tau * (1 - exp_term) - dt * exp_term) - tau * coef[0];
                coef[2] = 0.5 * dt * dt - tau * coef[0];
            }
        }
        return;
    }

public:
    Solver(const double kdof, const double omega, const double pr,
           const int vnum, const double vmax,
           const int xnum, const double xlength) : m_gas(kdof, omega, pr),
                                                   m_vs(vnum, vmax),
                                                   m_mesh(xnum + 2, xlength),
                                                   m_cells(xnum + 2, Cell(vnum)),
                                                   m_faces(xnum + 1, Face())
    {
        std::cout << "Solver : ff size = " << m_cells[m_cells.size() - 1].m_df.size() << std::endl;
    }

    inline double getResidual() { return std::max(std::max(m_residual[0], m_residual[1]), m_residual[2]); }

    void initialize(const double pl[], const double pr[])
    {
        const size_t ncells = m_mesh.numberCells();
        const size_t nm = ncells / 2;
        const size_t mod = ncells % 2;
        const double kdof = m_gas.getKdof();
        double wl[3], wr[3];
        m_gas.computeConservedValue(pl, wl);
        m_gas.computeConservedValue(pr, wr);
        for (size_t i = 0; i < ncells; i++)
        {
            if (i < nm)
            {
                m_cells[i].m_ww[0] = wl[0];
                m_cells[i].m_ww[1] = wl[1];
                m_cells[i].m_ww[2] = wl[2];
                m_vs.computeMaxwell(kdof, pl, m_cells[i].m_ff, m_cells[i].m_hh);
            }
            else if (i >= nm + mod)
            {
                m_cells[i].m_ww[0] = wr[0];
                m_cells[i].m_ww[1] = wr[1];
                m_cells[i].m_ww[2] = wr[2];
                m_vs.computeMaxwell(kdof, pr, m_cells[i].m_ff, m_cells[i].m_hh);
            }
            else
            {
                double pm[3];
                pm[0] = 0.5 * (pl[0] + pr[0]);
                pm[1] = 0.5 * (pl[1] + pr[1]);
                pm[2] = 0.5 * (pl[2] + pr[2]);
                m_gas.computeConservedValue(pr, m_cells[i].m_ww);
                m_vs.computeMaxwell(kdof, pm, m_cells[i].m_ff, m_cells[i].m_hh);
            }
            m_cells[i].setDeltaZero();
        }
    }
    int dumpSolution(const int step = 0)
    {
        std::stringstream filename_stream;
        filename_stream << "solution/step-" << std::setw(6) << std::setfill('0') << step << ".csv";
        std::string filename = filename_stream.str();

        // Open the file for writing.
        std::ofstream outfile(filename);

        // Check if the file was opened successfully.
        if (!outfile.is_open())
        {
            std::cerr << "Error opening file: " << filename << std::endl;
            return 1;
        }

        outfile << "x,Density,Velocity,Temperature\n";
        const size_t ncells = m_mesh.numberCells();
        double pp[3];
        for (size_t i = 1; i < ncells - 1; i++)
        {
            m_gas.computePrimitiveValue(m_cells[i].m_ww, pp);
            const double x = m_mesh.cellCenter(i);
            outfile << x << ", "
                    << pp[0] << ", "
                    << pp[1] << ", "
                    << 1.0 / pp[2] << std::endl;
        }
        outfile.close();
        m_output.push_back(step);
        return 0;
    }
    void setBoundaryCondition()
    {
        // constant value in left and right ghost cells
    }

    void reconstructRight(const double vl, const double vc, const double vr, const double rdx, double &fr, double &grad)
    {
        const double sl = vc - vl;
        const double sr = vr - vc;
        const double slr = sl * sr;
        if (slr > 0.0)
        {
            const double delta = slr / (sl + sr);
            fr = vc + delta;
            grad = delta * 2.0 * rdx;
        }
        else
        {
            fr = vc;
            grad = 0.0;
        }
    }

    void reconstructLeft(const double vl, const double vc, const double vr, const double rdx, double &fl, double &grad)
    {
        const double sl = vc - vl;
        const double sr = vr - vc;
        const double slr = sl * sr;
        if (slr > 0.0)
        {
            const double delta = slr / (sl + sr);
            fl = vc - delta;
            grad = delta * 2.0 * rdx;
        }
        else
        {
            fl = vc;
            grad = 0.0;
        }
    }

    void computeTransportFluxGhost(const size_t ci, const double coef[2])
    {
        const size_t vnum = m_vs.getVelocityNumber();
        const size_t hnum = vnum / 2;
        const double dx = m_mesh.cellSize();
        const double rdx = 1.0 / dx;
        double ff, hh, fx, hx;
        double ww[3];
        double flux_ff[3], flux_fx[3];

        for (int i = 0; i < 3; i++)
        {
            ww[i] = 0.0;
            flux_ff[i] = 0.0;
            flux_fx[i] = 0.0;
        }
        const double dv = m_vs.getVelocityWeight();
        const double hdv = 0.5 * dv;

        // flux to left
        if (ci != 0)
        {
            const size_t nfi = ci - 1;
            for (size_t vi = 0; vi < hnum; vi++)
            {
                ff = m_cells[ci].m_ff[vi];
                hh = m_cells[ci].m_hh[vi];
                fx = 0.0;
                hx = 0.0;
                const double u = m_vs.getVelocityPoint(vi);
                const double u2 = u * u;
                const double u3 = u2 * u;

                // macro flux
                ww[0] += ff;
                ww[1] += ff * u;
                ww[2] += ff * u2 + hh;

                flux_ff[0] += u * ff;
                flux_ff[1] += u2 * ff;
                flux_ff[2] += u * (ff * u2 + hh);

                flux_fx[0] += u2 * fx;
                flux_fx[1] += u3 * fx;
                flux_fx[2] += u2 * (fx * u2 + hx);

                // micro flux
                const double microflux_f = u * ff * coef[0] + u2 * fx * coef[1];
                const double microflux_h = u * hh * coef[0] + u2 * hx * coef[1];
                m_cells[ci - 1].m_df[vi] -= microflux_f;
                m_cells[ci - 1].m_dh[vi] -= microflux_h;
            }
            m_faces[nfi].m_accum_wr[0] = ww[0] * dv;
            m_faces[nfi].m_accum_wr[1] = ww[1] * dv;
            m_faces[nfi].m_accum_wr[2] = ww[2] * hdv;

            m_faces[nfi].m_flux_fr[0] = (flux_ff[0] * coef[0] + flux_fx[0] * coef[1]) * dv;
            m_faces[nfi].m_flux_fr[1] = (flux_ff[1] * coef[0] + flux_fx[1] * coef[1]) * dv;
            m_faces[nfi].m_flux_fr[2] = (flux_ff[2] * coef[0] + flux_fx[2] * coef[1]) * hdv;
        }
        else
        {
            const size_t pfi = ci;
            // flux to right
            for (int i = 0; i < 3; i++)
            {
                ww[i] = 0.0;
                flux_ff[i] = 0.0;
                flux_fx[i] = 0.0;
            }
            for (size_t vi = hnum; vi < vnum; vi++)
            {
                ff = m_cells[ci].m_ff[vi];
                hh = m_cells[ci].m_hh[vi];
                fx = 0.0;
                hx = 0.0;
                // macro flux
                const double u = m_vs.getVelocityPoint(vi);
                const double u2 = u * u;
                const double u3 = u2 * u;
                ww[0] += ff;
                ww[1] += ff * u;
                ww[2] += ff * u2 + hh;

                flux_ff[0] += u * ff;
                flux_ff[1] += u2 * ff;
                flux_ff[2] += u * (ff * u2 + hh);

                flux_fx[0] += u2 * fx;
                flux_fx[1] += u3 * fx;
                flux_fx[2] += u2 * (fx * u2 + hx);
                // micro flux
                const double microflux_f = u * ff * coef[0] + u2 * fx * coef[1];
                const double microflux_h = u * hh * coef[0] + u2 * hx * coef[1];
                m_cells[ci + 1].m_df[vi] += microflux_f;
                m_cells[ci + 1].m_dh[vi] += microflux_h;
            }

            m_faces[pfi].m_accum_wl[0] = ww[0] * dv;
            m_faces[pfi].m_accum_wl[1] = ww[1] * dv;
            m_faces[pfi].m_accum_wl[2] = ww[2] * hdv;

            m_faces[pfi].m_flux_fl[0] = (flux_ff[0] * coef[0] + flux_fx[0] * coef[1]) * dv;
            m_faces[pfi].m_flux_fl[1] = (flux_ff[1] * coef[0] + flux_fx[1] * coef[1]) * dv;
            m_faces[pfi].m_flux_fl[2] = (flux_ff[2] * coef[0] + flux_fx[2] * coef[1]) * hdv;
        }
    }

    void computeTransportFlux(const size_t ci, const double coef_l[2], const double coef_r[2])
    {
        const size_t ncells = m_mesh.numberCells();
        if (ci == 0 || ci == ncells - 1)
        {
            computeTransportFluxGhost(ci, coef_l);
            return;
        }
        const size_t vnum = m_vs.getVelocityNumber();
        const size_t hnum = vnum / 2;
        const size_t nfi = ci - 1;
        const size_t pfi = ci;
        const double dx = m_mesh.cellSize();
        const double rdx = 1.0 / dx;
        double ff, hh, fx, hx;
        double ww[3];
        double flux_ff[3], flux_fx[3];

        for (int i = 0; i < 3; i++)
        {
            ww[i] = 0.0;
            flux_ff[i] = 0.0;
            flux_fx[i] = 0.0;
        }
        const double dv = m_vs.getVelocityWeight();
        const double hdv = 0.5 * dv;

        // flux to left
        for (size_t vi = 0; vi < hnum; vi++)
        {
            reconstructLeft(m_cells[ci - 1].m_ff[vi], m_cells[ci].m_ff[vi], m_cells[ci + 1].m_ff[vi], rdx, ff, fx);
            reconstructLeft(m_cells[ci - 1].m_hh[vi], m_cells[ci].m_hh[vi], m_cells[ci + 1].m_hh[vi], rdx, hh, hx);
            const double u = m_vs.getVelocityPoint(vi);
            const double u2 = u * u;
            const double u3 = u2 * u;

            // macro flux
            ww[0] += ff;
            ww[1] += ff * u;
            ww[2] += ff * u2 + hh;

            flux_ff[0] += u * ff;
            flux_ff[1] += u2 * ff;
            flux_ff[2] += u * (ff * u2 + hh);

            flux_fx[0] += u2 * fx;
            flux_fx[1] += u3 * fx;
            flux_fx[2] += u2 * (fx * u2 + hx);

            // micro flux
            const double microflux_f = u * ff * coef_l[0] + u2 * fx * coef_l[1];
            const double microflux_h = u * hh * coef_l[0] + u2 * hx * coef_l[1];
            m_cells[ci - 1].m_df[vi] -= microflux_f;
            m_cells[ci - 1].m_dh[vi] -= microflux_h;
            m_cells[ci].m_df[vi] += microflux_f;
            m_cells[ci].m_dh[vi] += microflux_h;
        }
        m_faces[nfi].m_accum_wr[0] = ww[0] * dv;
        m_faces[nfi].m_accum_wr[1] = ww[1] * dv;
        m_faces[nfi].m_accum_wr[2] = ww[2] * hdv;

        m_faces[nfi].m_flux_fr[0] = (flux_ff[0] * coef_l[0] + flux_fx[0] * coef_l[1]) * dv;
        m_faces[nfi].m_flux_fr[1] = (flux_ff[1] * coef_l[0] + flux_fx[1] * coef_l[1]) * dv;
        m_faces[nfi].m_flux_fr[2] = (flux_ff[2] * coef_l[0] + flux_fx[2] * coef_l[1]) * hdv;

        // flux to right
        for (int i = 0; i < 3; i++)
        {
            ww[i] = 0.0;
            flux_ff[i] = 0.0;
            flux_fx[i] = 0.0;
        }
        for (size_t vi = hnum; vi < vnum; vi++)
        {
            reconstructRight(m_cells[ci - 1].m_ff[vi], m_cells[ci].m_ff[vi], m_cells[ci + 1].m_ff[vi], rdx, ff, fx);
            reconstructRight(m_cells[ci - 1].m_hh[vi], m_cells[ci].m_hh[vi], m_cells[ci + 1].m_hh[vi], rdx, hh, hx);
            // macro flux
            const double u = m_vs.getVelocityPoint(vi);
            const double u2 = u * u;
            const double u3 = u2 * u;
            ww[0] += ff;
            ww[1] += ff * u;
            ww[2] += ff * u2 + hh;

            flux_ff[0] += u * ff;
            flux_ff[1] += u2 * ff;
            flux_ff[2] += u * (ff * u2 + hh);

            flux_fx[0] += u2 * fx;
            flux_fx[1] += u3 * fx;
            flux_fx[2] += u2 * (fx * u2 + hx);
            // micro flux
            const double microflux_f = u * ff * coef_r[0] + u2 * fx * coef_r[1];
            const double microflux_h = u * hh * coef_r[0] + u2 * hx * coef_r[1];
            m_cells[ci].m_df[vi] -= microflux_f;
            m_cells[ci].m_dh[vi] -= microflux_h;
            m_cells[ci + 1].m_df[vi] += microflux_f;
            m_cells[ci + 1].m_dh[vi] += microflux_h;
        }

        m_faces[pfi].m_accum_wl[0] = ww[0] * dv;
        m_faces[pfi].m_accum_wl[1] = ww[1] * dv;
        m_faces[pfi].m_accum_wl[2] = ww[2] * hdv;

        m_faces[pfi].m_flux_fl[0] = (flux_ff[0] * coef_r[0] + flux_fx[0] * coef_r[1]) * dv;
        m_faces[pfi].m_flux_fl[1] = (flux_ff[1] * coef_r[0] + flux_fx[1] * coef_r[1]) * dv;
        m_faces[pfi].m_flux_fl[2] = (flux_ff[2] * coef_r[0] + flux_fx[2] * coef_r[1]) * hdv;
    }

    double computeCollisionFlux(const double wl[], const double wr[],
                                const double wxl[], const double wxr[],
                                const double dt, double flux[])
    {
        double pl[3], pr[3];
        m_gas.computePrimitiveValue(wl, pl);
        m_gas.computePrimitiveValue(wr, pr);

        double pos_u[3], mom_xl[3];
        double neg_u[3], mom_xr[3];
        m_gas.getMomentPositive(pl[1], pl[2], 2, pos_u);
        m_gas.getMomentNegative(pr[1], pr[2], 2, neg_u);
        m_gas.getMomentXi(pl[2], mom_xl);
        m_gas.getMomentXi(pr[2], mom_xr);

        double ww[3], pp[3];
        ww[0] = pl[0] * pos_u[0] + pr[0] * neg_u[0];
        ww[1] = pl[0] * pos_u[1] + pr[0] * neg_u[1];
        ww[2] = pl[0] * (pos_u[2] + pos_u[0] * mom_xl[1]) + pr[0] * (neg_u[2] + neg_u[0] * mom_xr[1]);
        ww[2] *= 0.5;
        m_gas.computePrimitiveValue(ww, pp);
        double mom_u[7], mom_x[3];
        m_gas.getMomentComplete(pp[1], pp[2], 6, mom_u);
        m_gas.getMomentXi(pp[2], mom_x);

        const double dx = m_mesh.cellSize();
        const double tau = m_gas.computeTau(pp[0], pp[2]);
        const double tau_n = tau + dt * std::abs(pl[0] * pr[2] - pl[2] * pr[0]) / (pl[0] * pr[2] + pl[2] * pr[0]);
        double wx[3], ax[3];
        for (int vi = 0; vi < 3; vi++)
        {
            wx[vi] = 0.5 * (wxl[vi] + wxr[vi]) + (wr[vi] - wl[vi]) / dx;
        }
        m_gas.getMicroslope(pp, wx, ax);

        double ugx[3], wt[3], at[3];
        m_gas.getMomentSlopePsi(mom_u, mom_x, ax, 1, 0, ugx);
        wt[0] = -pp[0] * ugx[0];
        wt[1] = -pp[0] * ugx[1];
        wt[2] = -pp[0] * ugx[2];
        m_gas.getMicroslope(pp, wt, at);

        double flux_g0[3], flux_gx[3], flux_gt[3];
        m_gas.getMomentPsi(mom_u, mom_x, 1, 0, flux_g0);
        m_gas.getMomentSlopePsi(mom_u, mom_x, ax, 2, 0, flux_gx);
        m_gas.getMomentSlopePsi(mom_u, mom_x, at, 1, 0, flux_gt);

        double coef[3];
        collisionCoefficients(dt, tau_n, coef);
        for (int vi = 0; vi < 3; vi++)
        {
            flux[vi] = (coef[0] * flux_g0[vi] + coef[1] * flux_gx[vi] + coef[2] * flux_gt[vi]) * pp[0];
        }
        return tau_n;
    }

    void computeFaceFlux(const double dt)
    {
        const size_t ncells = m_mesh.numberCells();
        const double dx = m_mesh.cellSize();
        // reconstruction
        for (size_t ci = 1; ci < ncells - 1; ci++)
        {
            for (int vi = 0; vi < 3; vi++)
            {
                m_cells[ci].m_wx[vi] = vanLeer(m_cells[ci - 1].m_ww[vi],
                                               m_cells[ci].m_ww[vi],
                                               m_cells[ci + 1].m_ww[vi], dx);
            }
        }
        // compute collision flux across face
        const double hdx = 0.5 * dx;
        double wl[3], wr[3];
        for (size_t fi = 0; fi < ncells - 1; fi++)
        {
            const size_t lci = fi;
            const size_t rci = fi + 1;
            for (int vi = 0; vi < 3; vi++)
            {
                wl[vi] = m_cells[lci].m_ww[vi] + m_cells[lci].m_wx[vi] * hdx;
                wr[vi] = m_cells[rci].m_ww[vi] - m_cells[rci].m_wx[vi] * hdx;
            }
            m_faces[fi].m_tau = computeCollisionFlux(wl, wr, m_cells[lci].m_wx, m_cells[rci].m_wx,
                                                     dt, m_faces[fi].m_flux_g0);
        }

        double coef_l[2], coef_r[2];
        for (size_t ci = 0; ci < ncells; ci++)
        {
            const size_t lfi = (ci >= 1) ? ci - 1 : 0;
            const size_t rfi = std::min(ci, ncells - 2);
            const double tau_l = m_faces[lfi].m_tau;
            const double tau_r = m_faces[rfi].m_tau;
            transportCoefficients(dt, tau_l, coef_l);
            transportCoefficients(dt, tau_r, coef_r);
            computeTransportFlux(ci, coef_l, coef_r);
        }
    }

    void updateSolution(const double dt)
    {
        const size_t ncells = m_mesh.numberCells();
        const double dx = m_mesh.cellSize();
        const double rdx = 1.0 / dx;
        const double kdof = m_gas.getKdof();
        const double pr = m_gas.getPr();

        //-------------------
        // update macro var
        //-------------------
        for (size_t ci = 1; ci < ncells - 1; ci++)
        {
            const size_t nfi = ci - 1;
            const size_t pfi = ci;
            for (int wi = 0; wi < 3; wi++)
            {
                m_cells[ci].m_dw[wi] = (m_faces[nfi].m_flux_fl[wi] + m_faces[nfi].m_flux_fr[wi] -
                                        m_faces[pfi].m_flux_fl[wi] - m_faces[pfi].m_flux_fr[wi] +
                                        m_faces[nfi].m_flux_g0[wi] - m_faces[pfi].m_flux_g0[wi]) *
                                       rdx;
                m_cells[ci].m_ww[wi] += m_cells[ci].m_dw[wi];
            }
        }
        //-------------------------------------------------------
        // reconstruction for next step and update collision term
        //-------------------------------------------------------
        for (size_t ci = 1; ci < ncells - 1; ci++)
        {
            for (int vi = 0; vi < 3; vi++)
            {
                m_cells[ci].m_wx[vi] = vanLeer(m_cells[ci - 1].m_ww[vi],
                                               m_cells[ci].m_ww[vi],
                                               m_cells[ci + 1].m_ww[vi], dx);
            }
        }

        //-------------------
        // update micro var
        //-------------------
        double pp[3];
        for (size_t ci = 1; ci < ncells - 1; ci++)
        {
            m_gas.computePrimitiveValue(m_cells[ci].m_ww, pp);
            const double tau = m_gas.computeTau(pp[0], pp[2]);
            if (is_vel_dep)
            {
                m_vs.computeVelocityDependentTau(pp[1], pp[2]);
            }

            // (1) update solution from transport flux
            const size_t vnum = m_vs.getVelocityNumber();
            for (size_t vi = 0; vi < vnum; vi++)
            {
                m_cells[ci].m_ff[vi] += m_cells[ci].m_df[vi] * rdx;
                m_cells[ci].m_hh[vi] += m_cells[ci].m_dh[vi] * rdx;
            }
            // (2) update loss term
            double tmp_ww[3], tmp_pp[3];
            tmp_ww[0] = 0.0;
            tmp_ww[1] = 0.0;
            tmp_ww[2] = 0.0;
            for (size_t vi = 0; vi < vnum; vi++)
            {
                const double tau_s = m_vs.getTauScale(vi) * tau;
                const double coef_loss = tau_s / (tau_s + dt);
                m_cells[ci].m_ff[vi] *= coef_loss;
                m_cells[ci].m_hh[vi] *= coef_loss;
            }

            // (2) compute equilibrium state
            if (is_maxwell)
            {
                m_vs.computeMaxwell(kdof, pp);
            }
            else
            {
                const double qx = m_cells[ci].m_heatflux;
                m_vs.computeShakhov(kdof, pr, qx, pp);
            }

            // (3) update collisional distribution (gain term)
            const std::vector<double> &feq = m_vs.getDensityEquilibrium();
            const std::vector<double> &heq = m_vs.getEnergyEquilibrium();
            if (is_sample_slope && !is_dvm)
            {
                const double qx = m_cells[ci].m_heatflux;
                double aa[3];
                m_gas.getMicroslope(pp, m_cells[ci].m_wx, aa);
                m_vs.computeUpdatedEquilibrium(kdof, pr, qx, pp, tau, dt, aa);
            }
            for (size_t vi = 0; vi < vnum; vi++)
            {
                const double tau_s = m_vs.getTauScale(vi) * tau;
                const double coef_gain = dt / (tau_s + dt);
                m_cells[ci].m_ff[vi] += feq[vi] * coef_gain;
                m_cells[ci].m_hh[vi] += heq[vi] * coef_gain;
            }
            // (4) update heat flux
            if (!is_maxwell)
            {
                m_cells[ci].m_heatflux = m_vs.sumHeatflux(m_cells[ci].m_ff, m_cells[ci].m_hh, pp[1]);
            }
        }
        // compute residual
        m_residual[0] = 0.0;
        m_residual[1] = 0.0;
        m_residual[2] = 0.0;
        for (size_t ci = 1; ci < ncells - 1; ci++)
        {
            m_residual[0] = std::max(m_residual[0], std::abs(m_cells[ci].m_dw[0]));
            m_residual[1] = std::max(m_residual[1], std::abs(m_cells[ci].m_dw[1]));
            m_residual[2] = std::max(m_residual[2], std::abs(m_cells[ci].m_dw[2]));
        }

        // reset cells
        for (size_t ci = 0; ci < ncells; ci++)
        {
            m_cells[ci].setDeltaZero();
        }
        // reset faces
        for (size_t fi = 0; fi < ncells - 1; fi++)
        {
            m_faces[fi].setZero();
        }
    }
};

int main()
{
    // Solver
    double pl[3], pr[3];
    pl[0] = g_density_l;
    pl[1] = g_velocity_l;
    pl[2] = g_lambda_l;
    pr[0] = g_density_r;
    pr[1] = g_velocity_r;
    pr[2] = g_lambda_r;


    Solver solver(g_kdof, g_omega, g_pr, g_vnum, g_vmax, g_xnum, g_xlength);
    solver.initialize(pl, pr);

    const double dt = 0.5 * g_xlength / (g_xnum * g_vmax);
    double residual = 1.0;
    int step = 0;
    while (residual > g_residual && step < g_end_steps)
    {
        if (step % g_output_steps == 0)
        {
            solver.dumpSolution(step);
            std::cout << " output at step " << step << std::endl;
        }
        solver.setBoundaryCondition();
        solver.computeFaceFlux(dt);
        solver.updateSolution(dt);
        residual = solver.getResidual();
        if (step % 10 == 0)
        {

            std::cout << "step = " << std::setw(7) << step << ", residual = " << residual << std::endl;
        }
        step++;
    }
    std::cout << "End at step = " << step << std::endl;
    solver.dumpSolution(step);

    return 0;
}
