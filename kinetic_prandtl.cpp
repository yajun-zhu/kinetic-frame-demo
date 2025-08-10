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
const int g_xnum = 20;
const double g_xlength = 1.0;

// velocity space
const int g_unum = 80;
const int g_vnum = 80;
const double g_vmax = 6.0;
const double g_umax = 6.0;

// gas property
const double g_kdof = 3.0;
const double g_pr = 2.5;

// parameter for couette
const double Ec = 40.0;
const double Rgas = 0.5;
const double Cp = (g_kdof + 4) * 0.5 * Rgas;
const double Uwall = 0.2;
const double DeltaTemp = Uwall * Uwall / Cp / Ec;

// left state
const double g_density_l = 1.0;
const double g_velocityX_l = 0.0;
const double g_velocityY_l = 0.0;
const double g_lambda_l = 1.0;

// right state
const double g_density_r = 1.0;
const double g_velocityX_r = 0.0;
const double g_velocityY_r = 0.0;
const double g_lambda_r = 1.0;

// inlet/outlet, or left and right walls
const double g_velocityX_bcl = 0.0;
const double g_velocityY_bcl = 0.0;
const double g_lambda_bcl = 1.0;

const double g_velocityX_bcr = 0.0;
const double g_velocityY_bcr = Uwall;
const double g_lambda_bcr = 1.0 / (1.0 + DeltaTemp);

// Knudsen number
const double g_knudsen = 1.0E-5;
const double g_density_ref = 1.0;
const double g_lambda_ref = 1.0;
const double g_omega = 0.81;
const double g_beta = 3.2;
const double g_mu_ref = 0.01;

// Evolution
const int g_end_steps = 100000;
const int g_output_steps = 10000;
const double g_residual = 1.0E-12;

// Collision Model
const bool is_dvm = false;
const bool is_maxwell = true;
const bool is_sample_slope = false;
const bool is_gks = false;

// Tau
const bool is_vel_dep = false;
const bool is_const_tau = true;

class Gas
{
    double m_kdof;      // internal dof
    double m_omega;     // temperature index
    double m_pr;        // prandtl number
    double m_mu_ref;    // reference mu for macro dynamic viscosity
    double m_micro_aux; // aux value for tau calculation
    double m_macro_aux; // aux value for tau calculation
public:
    Gas(const double kdof, const double omega, const double pr, const double mu_ref = 0.0) : m_kdof(kdof),
                                                                                             m_omega(omega),
                                                                                             m_pr(pr),
                                                                                             m_mu_ref(mu_ref)
    {
        m_micro_aux = g_density_ref * g_knudsen * sqrt(M_PI / g_lambda_ref) * std::pow(g_lambda_ref, omega) * 2.0 / g_beta;
        m_macro_aux = m_mu_ref * std::pow(g_lambda_ref, omega) * 0.5;
        if (is_const_tau)
        {
            m_micro_aux *= std::pow(g_lambda_ref, 1 - m_omega) / g_density_ref;
            m_macro_aux *= std::pow(g_lambda_ref, 1 - m_omega) / g_density_ref;
        }

        std::cout << "Gas Propery   :  kdof = " << m_kdof << std::endl;
        std::cout << "                omega = " << m_omega << std::endl;
        std::cout << "                   Pr = " << m_pr << std::endl;
        std::cout << "----------------------------------------" << std::endl;
    }

    double computeTau(const double density, const double lambda)
    {
        if (is_const_tau)
        {
            return m_micro_aux;
        }
        else
        {
            return m_micro_aux * std::pow(lambda, 1 - m_omega) / density;
        }
    }
    double computePhysicalTau(const double density, const double lambda)
    {
        if (m_macro_aux > 1.0E-14)
        {
            if (is_const_tau)
            {
                return m_macro_aux;
            }
            else
            {
                return m_macro_aux * std::pow(lambda, 1 - m_omega) / density;
            }
        }
        else
        {
            return computeTau(density, lambda);
        }
    }

    void computeConservedValue(const double pp[], double ww[]) const
    {
        ww[0] = pp[0];
        ww[1] = pp[0] * pp[1];
        ww[2] = pp[0] * pp[2];
        ww[3] = pp[0] * 0.5 * (pp[1] * pp[1] + pp[2] * pp[2] + 0.5 * (m_kdof + 2) / pp[3]);
    }
    void computePrimitiveValue(const double ww[], double pp[]) const
    {
        pp[0] = ww[0];
        pp[1] = ww[1] / pp[0];
        pp[2] = ww[2] / pp[0];
        pp[3] = 0.5 * (m_kdof + 2) * ww[0] * ww[0] / (ww[3] * ww[0] * 2.0 - ww[1] * ww[1] - ww[2] * ww[2]);
    }
    inline double getKdof() const { return m_kdof; }
    inline double getPr() const { return m_pr; }
    void getMicroslope(const double pp[], const double bb[], double aa[])
    {
        const double dof = m_kdof + 2;
        const double dens = pp[0];
        const double u = pp[1];
        const double v = pp[2];
        const double lmd = pp[3];

        const double two_lmd = 2.0 * lmd;
        double cc = u * u + v * v + dof / two_lmd;
        double r3 = 2.0 * bb[3] - cc * bb[0];
        double r2 = bb[2] - v * bb[0];
        double r1 = bb[1] - u * bb[0];
        double a3 = two_lmd * two_lmd * (r3 - 2.0 * (v * r2 + u * r1));
        a3 = a3 / dof;
        double a2 = two_lmd * r2 - v * a3;
        double a1 = two_lmd * r1 - u * a3;
        double a0 = bb[0] - u * a1 - v * a2 - 0.5 * a3 * cc;
        double one_over_dens = 1.0 / dens;
        aa[0] = a0 * one_over_dens;
        aa[1] = a1 * one_over_dens;
        aa[2] = a2 * one_over_dens;
        aa[3] = a3 * one_over_dens * 0.5;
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
    void getMomentPsi(const double mom_u[], const double mom_v[], const double mom_x[],
                      const int nu, const int nv, const int nx, double *moment)
    {
        const double uv = mom_u[nu] * mom_v[nv];
        const double vx = mom_v[nv] * mom_x[nx];
        const double ux = mom_u[nu] * mom_x[nx];
        moment[0] = mom_u[nu] * vx;
        moment[1] = mom_u[nu + 1] * vx;
        moment[2] = mom_v[nv + 1] * ux;
        moment[3] = (mom_u[nu + 2] * vx + mom_v[nv + 2] * ux + mom_x[nx + 1] * uv) * 0.5;
        return;
    }
    void getMomentSlopePsi(const double mom_u[], const double mom_v[], const double mom_x[],
                           const double a[], const int nu, const double nv, const int nx, double moment[])
    {
        double mt[6][4];
        getMomentPsi(mom_u, mom_v, mom_x, nu, nv, nx, mt[0]);
        getMomentPsi(mom_u, mom_v, mom_x, nu + 1, nv, nx, mt[1]);
        getMomentPsi(mom_u, mom_v, mom_x, nu, nv + 1, nx, mt[2]);
        getMomentPsi(mom_u, mom_v, mom_x, nu + 2, nv, nx, mt[3]);
        getMomentPsi(mom_u, mom_v, mom_x, nu, nv + 2, nx, mt[4]);
        getMomentPsi(mom_u, mom_v, mom_x, nu, nv, nx + 1, mt[5]);
        for (int mvi = 0; mvi < 4; mvi++)
        {
            moment[mvi] = a[0] * mt[0][mvi] + a[1] * mt[1][mvi] + a[2] * mt[2][mvi] +
                          a[3] * (mt[3][mvi] + mt[4][mvi] + mt[5][mvi]);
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
    size_t m_unum;
    size_t m_vnum;
    size_t m_size;
    double m_umax;
    double m_vmax;
    double m_du;
    double m_dv;
    double m_dw; // weights
    std::vector<double> m_uu;
    std::vector<double> m_vv;
    std::vector<double> m_exp_u;
    std::vector<double> m_exp_v;
    std::vector<double> m_ff;
    std::vector<double> m_hh;
    std::vector<double> m_tau_scale;

public:
    VSpace(const int unum, const int vnum, const double umax, const double vmax)
    {
        m_unum = unum + (unum % 2);
        m_vnum = vnum + (vnum % 2);
        m_umax = umax;
        m_vmax = vmax;

        m_du = umax * 2.0 / m_unum;
        m_dv = vmax * 2.0 / m_vnum;
        m_dw = m_du * m_dv;
        m_size = m_unum * m_vnum;

        m_uu.resize(m_unum);
        m_vv.resize(m_vnum);
        m_exp_u.resize(m_unum);
        m_exp_v.resize(m_vnum);
        for (size_t i = 0; i < m_unum; i++)
        {
            m_uu[i] = (i + 0.5) * m_du - umax;
        }
        for (size_t i = 0; i < m_vnum; i++)
        {
            m_vv[i] = (i + 0.5) * m_dv - vmax;
        }

        m_ff.resize(m_size);
        m_hh.resize(m_size);
        m_tau_scale.resize(m_size);

        std::cout << "Velocity Space : unum = " << m_unum << std::endl;
        std::cout << "                 vnum = " << m_vnum << std::endl;
        std::cout << "                 umax = " << m_umax << std::endl;
        std::cout << "                 vmax = " << m_vmax << std::endl;
        std::cout << "                 du   = " << m_du << std::endl;
        std::cout << "                 dv   = " << m_dv << std::endl;
        std::cout << "                 dw   = " << m_dw << std::endl;
        std::cout << "----------------------------------------" << std::endl;
    }
    inline size_t getVelocityNumberX() { return m_unum; }
    inline size_t getVelocityNumberY() { return m_vnum; }
    inline size_t getTotalVelocityNumber() { return m_size; }
    inline double getVelocityX(const size_t ui) { return m_uu[ui]; }
    inline double getVelocityY(const size_t vi) { return m_vv[vi]; }
    inline double getVelocityWeight() { return m_dw; }
    inline const std::vector<double> &getDensityEquilibrium() { return m_ff; }
    inline const std::vector<double> &getEnergyEquilibrium() { return m_hh; }
    inline double getTauScale(const size_t ki)
    {
        if (is_vel_dep)
        {
            return m_tau_scale[ki];
        }
        else
        {
            return 1.0;
        }
    }

    void computeMaxwell(const double kdof, const double pp[], std::vector<double> &ff, std::vector<double> &hh)
    {
        const double coef_f = pp[0] * pp[3] / M_PI;
        const double coef_h = coef_f * kdof * 0.5 / pp[3];
        for (size_t i = 0; i < m_unum; i++)
        {
            const double cx = m_uu[i] - pp[1];
            m_exp_u[i] = exp(-pp[3] * cx * cx);
        }
        for (size_t j = 0; j < m_vnum; j++)
        {
            const double cy = m_vv[j] - pp[2];
            m_exp_v[j] = exp(-pp[3] * cy * cy);
        }

        for (size_t j = 0; j < m_vnum; j++)
        {
            const double exp_vf = m_exp_v[j] * coef_f;
            const double exp_vh = m_exp_v[j] * coef_h;
            const size_t kj = j * m_unum;
            for (size_t i = 0; i < m_unum; i++)
            {
                const size_t k = kj + i;
                ff[k] = exp_vf * m_exp_u[i];
                hh[k] = exp_vh * m_exp_u[i];
            }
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
        ww[3] = 0.0;
        for (size_t j = 0; j < m_vnum; j++)
        {
            const double v = m_vv[j];
            const double v2 = v * v;
            const size_t kj = j * m_unum;
            for (size_t i = 0; i < m_unum; i++)
            {
                const double u = m_uu[i];
                const size_t k = kj + i;
                ww[0] += ff[k];
                ww[1] += ff[k] * u;
                ww[2] += ff[k] * v;
                ww[3] += ff[k] * (u * u + v2) + hh[k];
            }
        }
        ww[0] *= m_dw;
        ww[1] *= m_dw;
        ww[2] *= m_dw;
        ww[3] *= (m_dw * 0.5);
    }
    void sumMoments(double ww[])
    {
        sumMoments(m_ff, m_hh, ww);
    }
    void sumHeatflux(const std::vector<double> &ff, const std::vector<double> &hh,
                     const double ux, const double vy, double &qx, double &qy)
    {
        qx = 0.0;
        qy = 0.0;

        for (size_t j = 0; j < m_vnum; j++)
        {
            const double cy = m_vv[j] - vy;
            const double cy2 = cy * cy;
            const size_t kj = j * m_unum;
            for (size_t i = 0; i < m_unum; i++)
            {
                const size_t k = kj + i;
                const double cx = m_uu[i] - ux;
                const double cx2 = cx * cx;
                const double ccf = ff[k] * (cx2 + cy2) + hh[k];
                qx += cx * ccf;
                qy += cy * ccf;
            }
        }
        qx *= (m_dw * 0.5);
        qy *= (m_dw * 0.5);
    }
    void sumHeatflux(const double ux, const double vy, double &qx, double &qy)
    {
        sumHeatflux(m_ff, m_hh, ux, vy, qx, qy);
    }
    void computeShakhov(const double kdof, const double Pr, const double qx, const double qy,
                        const double pp[], std::vector<double> &ff, std::vector<double> &hh)
    {
        const double coef_cq = 4.0 * (1.0 - Pr) * pp[3] * pp[3] / ((4.0 + kdof) * pp[0]);
        const double coef_cc = 2.0 * pp[3];
        const double coef_f = pp[0] * pp[3] / M_PI;
        const double coef_h = coef_f * kdof * 0.5 / pp[3];

        for (size_t i = 0; i < m_unum; i++)
        {
            const double cx = m_uu[i] - pp[1];
            m_exp_u[i] = exp(-pp[3] * cx * cx);
        }
        for (size_t j = 0; j < m_vnum; j++)
        {
            const double cy = m_vv[j] - pp[2];
            m_exp_v[j] = exp(-pp[3] * cy * cy);
        }

        for (size_t j = 0; j < m_vnum; j++)
        {
            const double exp_vf = m_exp_v[j] * coef_f;
            const double exp_vh = m_exp_v[j] * coef_h;
            const double cy = m_vv[j] - pp[2];
            const double cy2 = cy * cy;
            const double cqy = cy * qy;

            const size_t kj = j * m_unum;
            for (size_t i = 0; i < m_unum; i++)
            {
                const size_t k = kj + i;
                const double tmp_f = exp_vf * m_exp_u[i];
                const double tmp_h = exp_vh * m_exp_u[i];
                const double cx = m_uu[i] - pp[1];
                const double cqx = cx * qx;
                const double cx2 = cx * cx;
                const double term_cq = coef_cq * (cqx + cqy);
                const double term_cc = coef_cc * (cx2 + cy2);
                ff[k] = tmp_f * (1.0 + term_cq * (term_cc - 4.0));
                hh[k] = tmp_h * (1.0 + term_cq * (term_cc - 2.0));
            }
        }
    }
    void computeShakhov(const double kdof, const double Pr, const double qx, const double qy, const double pp[])
    {
        computeShakhov(kdof, Pr, qx, qy, pp, m_ff, m_hh);
    }
    void computeVelocityDependentTau(const double ux, const double vy, const double lambda)
    {
        if (is_vel_dep)
        {
            const double tmp = sqrt(2.0 * lambda);
            for (size_t j = 0; j < m_vnum; j++)
            {
                const double cy = m_vv[j] - vy;
                const size_t kj = j * m_unum;
                for (size_t i = 0; i < m_unum; i++)
                {
                    const double cx = m_uu[i] - ux;
                    const double cc = cx * cx + cy * cy;
                    const double c = std::max(tmp * sqrt(cc), 1.0E-20);
                    const size_t k = kj + i;
                    if (c < 5.0)
                    {
                        m_tau_scale[k] = 1.0;
                    }
                    else
                    {
                        m_tau_scale[k] = 1.0 / (1.0 + 0.1 * c);
                    }
                }
            }
        }
    }
    void computeUpdatedEquilibrium(const double kdof, const double Pr, const double qx, const double qy, const double pp[],
                                   const double tau, const double dt, const double aa[])
    {

        const double coef_tau = tau * (1 - tau * (1 - exp(-dt / tau)) / dt);
        const double coef_cq = 4.0 * (1.0 - Pr) * pp[3] * pp[3] / ((4.0 + kdof) * pp[0]);
        const double coef_cc = 2.0 * pp[3];
        const double coef_f = pp[0] * pp[3] / M_PI;
        const double coef_h = coef_f * kdof * 0.5 / pp[3];
        const double coef_heq = coef_tau * 0.25 * kdof * (kdof + 2.0) / (pp[3] * pp[3]);

        for (size_t i = 0; i < m_unum; i++)
        {
            const double cx = m_uu[i] - pp[1];
            m_exp_u[i] = exp(-pp[3] * cx * cx);
        }
        for (size_t j = 0; j < m_vnum; j++)
        {
            const double cy = m_vv[j] - pp[2];
            m_exp_v[j] = exp(-pp[3] * cy * cy);
        }

        for (size_t j = 0; j < m_vnum; j++)
        {
            const double exp_vf = m_exp_v[j] * coef_f;
            const double exp_vh = m_exp_v[j] * coef_h;
            const double v = m_vv[j];
            const double v2 = v * v;
            const double cy = v - pp[2];
            const double cy2 = cy * cy;
            const double cqy = cy * qy;

            const size_t kj = j * m_unum;
            for (size_t i = 0; i < m_unum; i++)
            {
                const size_t k = kj + i;
                const double feq = exp_vf * m_exp_u[i];
                const double heq = exp_vh * m_exp_u[i];

                const double u = m_uu[i];
                const double u2 = u * u;
                const double cx = u - pp[1];
                const double cqx = cx * qx;
                const double cx2 = cx * cx;
                const double term_cq = coef_cq * (cqx + cqy);
                const double term_cc = coef_cc * (cx2 + cy2);
                const double ugx = u * (aa[0] + aa[1] * u + aa[2] * v + aa[3] * (u2 + v2));
                m_ff[k] = feq * (1.0 + term_cq * (term_cc - 4.0) - coef_tau * ugx) - coef_tau * (aa[3] * u) * heq;
                m_hh[k] = heq * (1.0 + term_cq * (term_cc - 2.0) - coef_tau * ugx) - coef_heq * (aa[3] * u) * feq;
            }
        }
    }
};

struct Cell
{
    double m_ww[4];
    double m_wx[4];
    double m_dw[4];
    double m_qx;
    double m_qy;
    std::vector<double> m_ff;
    std::vector<double> m_hh;
    std::vector<double> m_df;
    std::vector<double> m_dh;
    Cell(const size_t unum, const size_t vnum) : m_ff(unum * vnum),
                                                 m_hh(unum * vnum),
                                                 m_df(unum * vnum),
                                                 m_dh(unum * vnum)
    {
        m_wx[0] = 0.0;
        m_wx[1] = 0.0;
        m_wx[2] = 0.0;
        m_wx[3] = 0.0;
        m_qx = 0.0;
        m_qy = 0.0;
    }

    void setDeltaZero()
    {
        m_dw[0] = 0.0;
        m_dw[1] = 0.0;
        m_dw[2] = 0.0;
        m_dw[3] = 0.0;
        std::fill(m_df.begin(), m_df.end(), 0.0);
        std::fill(m_dh.begin(), m_dh.end(), 0.0);
    }
};

struct Face
{
    double m_tau;
    double m_accum_wl[4];
    double m_accum_wr[4];

    double m_flux_fl[4];
    double m_flux_fr[4];

    double m_flux_g0[4];
    void setZero()
    {
        for (int i = 0; i < 4; i++)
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
    double m_residual[4];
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

    double centralDiff(const double wn, const double wc, const double wp, const double dx)
    {
        return (wp - wn) / (2.0 * dx);
    }

    void transportCoefficients(const double dt, const double tau, double coef[])
    {
        if (is_dvm)
        {
            coef[0] = dt;
            coef[1] = -dt * dt * 0.5;
        }
        else if (is_gks)
        {
            coef[0] = 0.0;
            coef[1] = 0.0;
        }
        else
        {
            const double exp_term = exp(-dt / tau);
            coef[0] = tau * (1.0 - exp_term);
            coef[1] = -tau * (tau * (1 - exp_term) - dt * exp_term);
        }
        return;
    }
    void collisionCoefficients(const double dt, const double tau, const double tau_phy, double coef[])
    {
        if (is_dvm)
        {
            coef[0] = 0.0;
            coef[1] = 0.0;
            coef[2] = 0.0;
        }
        else if (is_gks)
        {
            coef[0] = dt;
            coef[1] = -tau_phy * dt;
            coef[2] = -tau_phy * dt + dt * dt * 0.5;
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
                coef[1] = tau * (tau * (1 - exp_term) - dt * exp_term) - tau_phy * coef[0];
                coef[2] = 0.5 * dt * dt - tau_phy * coef[0];
            }
        }
        return;
    }

public:
    Solver(const double kdof, const double omega, const double pr, const double mu_ref,
           const size_t unum, const size_t vnum,
           const double umax, const double vmax,
           const int xnum, const double xlength) : m_gas(kdof, omega, pr, mu_ref),
                                                   m_vs(unum, vnum, umax, vmax),
                                                   m_mesh(xnum + 2, xlength),
                                                   m_cells(xnum + 2, Cell(unum, vnum)),
                                                   m_faces(xnum + 1, Face())
    {
        std::cout << "Solver : ff size = " << m_cells[m_cells.size() - 1].m_df.size() << std::endl;
    }

    inline double getResidual()
    {
        double res = 0.0;
        for (int i = 0; i < 4; i++)
        {
            res = std::max(res, m_residual[i]);
        }
        return res;
    }

    double getCouetteVelocity(const double x)
    {
        return (x / g_xlength * Uwall);
    }

    double getCouetteTemperature(const double x, const double pr)
    {
        const double r = x / g_xlength;
        const double ratio = r + 0.5 * pr * Ec * r * (1.0 - r);
        return (1.0 + ratio * DeltaTemp);
    }

    void initialize(const double pl[], const double pr[])
    {
        const size_t ncells = m_mesh.numberCells();
        const double kdof = m_gas.getKdof();
        double pp[4];
        double sum_lambda = 0.0;
        // Provide the initial state from the reference solution with a deviation
        const double prandtl = m_gas.getPr() * 0.9;
        for (size_t i = 1; i < ncells - 1; i++)
        {
            const double x = m_mesh.cellCenter(i);
            const double tm = getCouetteTemperature(x, prandtl);
            sum_lambda += 1.0 / tm;
        }
        const double hp = (ncells - 2.0) / sum_lambda;
        for (size_t i = 1; i < ncells - 1; i++)
        {
            const double x = m_mesh.cellCenter(i);
            const double vy = getCouetteVelocity(x);
            const double tm = getCouetteTemperature(x, prandtl);

            pp[0] = hp / tm;
            pp[1] = 0.5 * (pl[1] + pr[1]);
            pp[2] = vy;
            pp[3] = 1.0 / tm;
            m_gas.computeConservedValue(pp, m_cells[i].m_ww);
            m_vs.computeMaxwell(kdof, pp, m_cells[i].m_ff, m_cells[i].m_hh);
            m_cells[i].setDeltaZero();
        }
        setBoundaryCondition();
    }
    int dumpSolution(const int step = 0)
    {
        std::stringstream filename_stream;
        filename_stream << "solution/couette-" << std::setw(6) << std::setfill('0') << step << ".csv";
        std::string filename = filename_stream.str();

        // Open the file for writing.
        std::ofstream outfile(filename);

        // Check if the file was opened successfully.
        if (!outfile.is_open())
        {
            std::cerr << "Error opening file: " << filename << std::endl;
            return 1;
        }

        outfile << "x,Density,VelocityX,VelocityY,Temperature,RefTemperature\n";
        const size_t ncells = m_mesh.numberCells();
        double pp[4];
        const double prandtl = m_gas.getPr();
        for (size_t i = 1; i < ncells - 1; i++)
        {
            m_gas.computePrimitiveValue(m_cells[i].m_ww, pp);
            const double x = m_mesh.cellCenter(i);
            outfile << x << ", "
                    << pp[0] << ", "
                    << pp[1] << ", "
                    << pp[2] << ", "
                    << 1.0 / pp[3] << ", "
                    << getCouetteTemperature(x, prandtl) << std::endl;
        }
        outfile.close();
        m_output.push_back(step);
        return 0;
    }

    void setBoundaryCondition()
    {
        // constant value in left and right ghost cells
        const double kdof = m_gas.getKdof();
        const size_t ncells = m_mesh.numberCells();

        double ww[4], pp[4];
        double pos_u[2], neg_u[2];
        const bool is_left_wall = true;
        if (is_left_wall)
        {
            // for micro distribution
            ww[0] = m_cells[1].m_ww[0];
            ww[1] = m_cells[1].m_ww[1];
            ww[2] = m_cells[1].m_ww[2];
            ww[3] = m_cells[1].m_ww[3];
            m_gas.computePrimitiveValue(ww, pp);
            m_gas.getMomentNegative(pp[1], pp[3], 1, neg_u);
            m_gas.getMomentPositive(g_velocityX_bcl, g_lambda_bcl, 1, pos_u);
            const double dens_w = -pp[0] * neg_u[1] / pos_u[1];
            const double inner_pres = pp[0] / pp[3]; // 2p
            pp[0] = dens_w;
            pp[1] = g_velocityX_bcl;
            pp[2] = g_velocityY_bcl;
            pp[3] = g_lambda_bcl;
            m_vs.computeMaxwell(kdof, pp, m_cells[0].m_ff, m_cells[0].m_hh);
            // for macro flow variables
            pp[0] = inner_pres * pp[3];
            m_gas.computeConservedValue(pp, ww);

            m_cells[0].m_ww[0] = ww[0] * 2 - m_cells[1].m_ww[0];
            m_cells[0].m_ww[1] = ww[1] * 2 - m_cells[1].m_ww[1];
            m_cells[0].m_ww[2] = ww[2] * 2 - m_cells[1].m_ww[2];
            m_cells[0].m_ww[3] = ww[3] * 2 - m_cells[1].m_ww[3];
        }
        else
        {
            pp[0] = g_density_l;
            pp[1] = g_velocityX_l;
            pp[2] = g_velocityY_l;
            pp[3] = g_lambda_l;
            m_gas.computeConservedValue(pp, ww);
            m_cells[0].m_ww[0] = ww[0];
            m_cells[0].m_ww[1] = ww[1];
            m_cells[0].m_ww[2] = ww[2];
            m_cells[0].m_ww[3] = ww[3];
            m_vs.computeMaxwell(kdof, pp, m_cells[0].m_ff, m_cells[0].m_hh);
        }

        const bool is_right_wall = true;
        if (is_right_wall)
        {
            // for micro distribution
            ww[0] = m_cells[ncells - 2].m_ww[0];
            ww[1] = m_cells[ncells - 2].m_ww[1];
            ww[2] = m_cells[ncells - 2].m_ww[2];
            ww[3] = m_cells[ncells - 2].m_ww[3];
            m_gas.computePrimitiveValue(ww, pp);
            m_gas.getMomentPositive(pp[1], pp[3], 1, pos_u);
            m_gas.getMomentNegative(g_velocityX_bcr, g_lambda_bcr, 1, neg_u);
            const double dens_w = -pp[0] * pos_u[1] / neg_u[1];
            const double inner_pres = pp[0] / pp[3]; // 2p
            pp[0] = dens_w;
            pp[1] = g_velocityX_bcr;
            pp[2] = g_velocityY_bcr;
            pp[3] = g_lambda_bcr;
            m_vs.computeMaxwell(kdof, pp, m_cells[ncells - 1].m_ff, m_cells[ncells - 1].m_hh);
            // for macro flow variables
            pp[0] = inner_pres * pp[3];
            m_gas.computeConservedValue(pp, ww);
            m_cells[ncells - 1].m_ww[0] = ww[0] * 2 - m_cells[ncells - 2].m_ww[0];
            m_cells[ncells - 1].m_ww[1] = ww[1] * 2 - m_cells[ncells - 2].m_ww[1];
            m_cells[ncells - 1].m_ww[2] = ww[2] * 2 - m_cells[ncells - 2].m_ww[2];
            m_cells[ncells - 1].m_ww[3] = ww[3] * 2 - m_cells[ncells - 2].m_ww[3];
        }
        else
        {
            pp[0] = g_density_r;
            pp[1] = g_velocityX_r;
            pp[2] = g_velocityY_r;
            pp[3] = g_lambda_r;
            m_gas.computeConservedValue(pp, ww);
            m_cells[ncells - 1].m_ww[0] = ww[0];
            m_cells[ncells - 1].m_ww[1] = ww[1];
            m_cells[ncells - 1].m_ww[2] = ww[2];
            m_cells[ncells - 1].m_ww[3] = ww[3];
            m_vs.computeMaxwell(kdof, pp, m_cells[ncells - 1].m_ff, m_cells[ncells - 1].m_hh);
        }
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
    double computeTimeStep()
    {
        const double dx = m_mesh.cellSize();
        const double tau = m_gas.computeTau(g_density_ref, g_lambda_ref);
        const double dt = std::min(dx / g_umax, g_lambda_bcr * dx * dx / tau);
        return 0.5 * dt;
    }
    double getReferenceTau()
    {
        return m_gas.computeTau(g_density_ref, g_lambda_ref);
    }
    void computeTransportFlux(const size_t ci, const double coef_l[2], const double coef_r[2])
    {
        const size_t ncells = m_mesh.numberCells();
        if (ci == 0 || ci == ncells - 1)
        {
            computeTransportFluxGhost(ci, coef_l);
            return;
        }
        const size_t unum = m_vs.getVelocityNumberX();
        const size_t vnum = m_vs.getVelocityNumberY();
        const size_t hnum = unum / 2;
        const size_t nfi = ci - 1;
        const size_t pfi = ci;
        const double dx = m_mesh.cellSize();
        const double rdx = 1.0 / dx;
        double ff, hh, fx, hx;
        double flux_ff[4], flux_fx[4];

        for (int i = 0; i < 4; i++)
        {
            flux_ff[i] = 0.0;
            flux_fx[i] = 0.0;
        }
        const double dw = m_vs.getVelocityWeight();
        const double hdw = 0.5 * dw;

        // flux to left
        for (size_t j = 0; j < vnum; j++)
        {
            const size_t kj = j * unum;
            const double v = m_vs.getVelocityY(j);
            const double v2 = v * v;
            for (size_t i = 0; i < hnum; i++)
            {
                const size_t k = kj + i;
                reconstructLeft(m_cells[ci - 1].m_ff[k], m_cells[ci].m_ff[k], m_cells[ci + 1].m_ff[k], rdx, ff, fx);
                reconstructLeft(m_cells[ci - 1].m_hh[k], m_cells[ci].m_hh[k], m_cells[ci + 1].m_hh[k], rdx, hh, hx);
                const double u = m_vs.getVelocityX(i);
                const double u2 = u * u;

                const double uf = u * ff;
                const double uh = u * hh;

                flux_ff[0] += uf;
                flux_ff[1] += uf * u;
                flux_ff[2] += uf * v;
                flux_ff[3] += uf * (u2 + v2) + uh;

                const double u2fx = u2 * fx;
                const double u2hx = u2 * hx;

                flux_fx[0] += u2fx;
                flux_fx[1] += u2fx * u;
                flux_fx[2] += u2fx * v;
                flux_fx[3] += u2fx * (u2 + v2) + u2hx;

                // micro flux
                const double microflux_f = uf * coef_l[0] + u2fx * coef_l[1];
                const double microflux_h = uh * coef_l[0] + u2hx * coef_l[1];
                m_cells[ci - 1].m_df[k] -= microflux_f;
                m_cells[ci - 1].m_dh[k] -= microflux_h;
                m_cells[ci].m_df[k] += microflux_f;
                m_cells[ci].m_dh[k] += microflux_h;
            }
        }

        m_faces[nfi].m_flux_fr[0] = (flux_ff[0] * coef_l[0] + flux_fx[0] * coef_l[1]) * dw;
        m_faces[nfi].m_flux_fr[1] = (flux_ff[1] * coef_l[0] + flux_fx[1] * coef_l[1]) * dw;
        m_faces[nfi].m_flux_fr[2] = (flux_ff[2] * coef_l[0] + flux_fx[2] * coef_l[1]) * dw;
        m_faces[nfi].m_flux_fr[3] = (flux_ff[3] * coef_l[0] + flux_fx[3] * coef_l[1]) * hdw;

        // flux to right
        for (int i = 0; i < 4; i++)
        {
            flux_ff[i] = 0.0;
            flux_fx[i] = 0.0;
        }
        for (size_t j = 0; j < vnum; j++)
        {
            const size_t kj = j * unum;
            const double v = m_vs.getVelocityY(j);
            const double v2 = v * v;
            for (size_t i = hnum; i < unum; i++)
            {
                const size_t k = kj + i;
                reconstructRight(m_cells[ci - 1].m_ff[k], m_cells[ci].m_ff[k], m_cells[ci + 1].m_ff[k], rdx, ff, fx);
                reconstructRight(m_cells[ci - 1].m_hh[k], m_cells[ci].m_hh[k], m_cells[ci + 1].m_hh[k], rdx, hh, hx);
                // macro flux
                const double u = m_vs.getVelocityX(i);
                const double u2 = u * u;

                const double uf = u * ff;
                const double uh = u * hh;

                flux_ff[0] += uf;
                flux_ff[1] += uf * u;
                flux_ff[2] += uf * v;
                flux_ff[3] += uf * (u2 + v2) + uh;

                const double u2fx = u2 * fx;
                const double u2hx = u2 * hx;

                flux_fx[0] += u2fx;
                flux_fx[1] += u2fx * u;
                flux_fx[2] += u2fx * v;
                flux_fx[3] += u2fx * (u2 + v2) + u2hx;

                // micro flux
                const double microflux_f = uf * coef_r[0] + u2fx * coef_r[1];
                const double microflux_h = uh * coef_r[0] + u2hx * coef_r[1];
                m_cells[ci].m_df[k] -= microflux_f;
                m_cells[ci].m_dh[k] -= microflux_h;
                m_cells[ci + 1].m_df[k] += microflux_f;
                m_cells[ci + 1].m_dh[k] += microflux_h;
            }
        }

        m_faces[pfi].m_flux_fl[0] = (flux_ff[0] * coef_r[0] + flux_fx[0] * coef_r[1]) * dw;
        m_faces[pfi].m_flux_fl[1] = (flux_ff[1] * coef_r[0] + flux_fx[1] * coef_r[1]) * dw;
        m_faces[pfi].m_flux_fl[2] = (flux_ff[2] * coef_r[0] + flux_fx[2] * coef_r[1]) * dw;
        m_faces[pfi].m_flux_fl[3] = (flux_ff[3] * coef_r[0] + flux_fx[3] * coef_r[1]) * hdw;
    }

    void computeTransportFluxGhost(const size_t ci, const double coef[2])
    {
        const size_t unum = m_vs.getVelocityNumberX();
        const size_t vnum = m_vs.getVelocityNumberY();
        const size_t hnum = unum / 2;
        const double dx = m_mesh.cellSize();
        const double rdx = 1.0 / dx;
        double ff, hh, fx, hx;
        double flux_ff[4], flux_fx[4];
        double ww[4], pp[4];

        for (int i = 0; i < 4; i++)
        {
            flux_ff[i] = 0.0;
            flux_fx[i] = 0.0;
        }
        const double dw = m_vs.getVelocityWeight();
        const double hdw = 0.5 * dw;

        // flux to left
        if (ci != 0)
        {
            const size_t nfi = ci - 1;
            double sum_mass = 0.0;
            for (size_t j = 0; j < vnum; j++)
            {
                const size_t kj = j * unum;
                for (size_t i = 0; i < hnum; i++)
                {
                    const size_t k = kj + i;
                    ff = m_cells[ci].m_ff[k];
                    const double u = m_vs.getVelocityX(i);
                    const double uf = u * ff;
                    sum_mass += uf;
                }
            }
            const double ratio = -m_faces[nfi].m_flux_fl[0] / (sum_mass * dw);
            for (size_t j = 0; j < vnum; j++)
            {
                const size_t kj = j * unum;
                const double v = m_vs.getVelocityY(j);
                const double v2 = v * v;
                for (size_t i = 0; i < hnum; i++)
                {
                    const size_t k = kj + i;
                    ff = m_cells[ci].m_ff[k] * ratio;
                    hh = m_cells[ci].m_hh[k] * ratio;
                    fx = 0.0;
                    hx = 0.0;
                    const double u = m_vs.getVelocityX(i);
                    const double u2 = u * u;

                    const double uf = u * ff;
                    const double uh = u * hh;

                    flux_ff[0] += uf;
                    flux_ff[1] += uf * u;
                    flux_ff[2] += uf * v;
                    flux_ff[3] += uf * (u2 + v2) + uh;

                    // micro flux
                    const double microflux_f = uf;
                    const double microflux_h = uh;
                    m_cells[ci - 1].m_df[k] -= microflux_f;
                    m_cells[ci - 1].m_dh[k] -= microflux_h;
                    m_cells[ci].m_df[k] += microflux_f;
                    m_cells[ci].m_dh[k] += microflux_h;
                }
            }

            m_faces[nfi].m_flux_fr[0] = flux_ff[0] * dw;
            m_faces[nfi].m_flux_fr[1] = flux_ff[1] * dw;
            m_faces[nfi].m_flux_fr[2] = flux_ff[2] * dw;
            m_faces[nfi].m_flux_fr[3] = flux_ff[3] * hdw;
        }
        else
        {
            const size_t pfi = ci;
            double sum_mass = 0.0;
            for (size_t j = 0; j < vnum; j++)
            {
                const size_t kj = j * unum;
                for (size_t i = hnum; i < unum; i++)
                {
                    const size_t k = kj + i;
                    ff = m_cells[ci].m_ff[k];
                    const double u = m_vs.getVelocityX(i);
                    const double uf = u * ff;
                    sum_mass += uf;
                }
            }
            const double ratio = -m_faces[pfi].m_flux_fr[0] / (sum_mass * dw);
            for (size_t j = 0; j < vnum; j++)
            {
                const size_t kj = j * unum;
                const double v = m_vs.getVelocityY(j);
                const double v2 = v * v;
                for (size_t i = hnum; i < unum; i++)
                {
                    const size_t k = kj + i;
                    ff = m_cells[ci].m_ff[k] * ratio;
                    hh = m_cells[ci].m_hh[k] * ratio;
                    // macro flux
                    const double u = m_vs.getVelocityX(i);
                    const double u2 = u * u;
                    const double uf = u * ff;
                    const double uh = u * hh;

                    flux_ff[0] += uf;
                    flux_ff[1] += uf * u;
                    flux_ff[2] += uf * v;
                    flux_ff[3] += uf * (u2 + v2) + uh;

                    // micro flux
                    const double microflux_f = uf;
                    const double microflux_h = uh;
                    m_cells[ci].m_df[k] -= microflux_f;
                    m_cells[ci].m_dh[k] -= microflux_h;
                    m_cells[ci + 1].m_df[k] += microflux_f;
                    m_cells[ci + 1].m_dh[k] += microflux_h;
                }
            }

            m_faces[pfi].m_flux_fl[0] = flux_ff[0] * dw;
            m_faces[pfi].m_flux_fl[1] = flux_ff[1] * dw;
            m_faces[pfi].m_flux_fl[2] = flux_ff[2] * dw;
            m_faces[pfi].m_flux_fl[3] = flux_ff[3] * hdw;
        }
    }

    double computeCollisionFlux(const double wl[], const double wr[],
                                const double wxl[], const double wxr[],
                                const double dt, double flux[], const bool fix_heatflux = true)
    {
        double pl[4], pr[4];
        m_gas.computePrimitiveValue(wl, pl);
        m_gas.computePrimitiveValue(wr, pr);

        double pos_u[3], mom_vl[3], mom_xl[3];
        double neg_u[3], mom_vr[3], mom_xr[3];
        m_gas.getMomentPositive(pl[1], pl[3], 2, pos_u);
        m_gas.getMomentComplete(pl[2], pl[3], 2, mom_vl);
        m_gas.getMomentNegative(pr[1], pr[3], 2, neg_u);
        m_gas.getMomentComplete(pr[2], pr[3], 2, mom_vr);
        m_gas.getMomentXi(pl[3], mom_xl);
        m_gas.getMomentXi(pr[3], mom_xr);

        double ww[4], pp[4];
        ww[0] = pl[0] * pos_u[0]             + pr[0] * neg_u[0];
        ww[1] = pl[0] * pos_u[1]             + pr[0] * neg_u[1];
        ww[2] = pl[0] * pos_u[0] * mom_vl[1] + pr[0] * neg_u[0] * mom_vr[1];
        ww[3] = pl[0] * (pos_u[2] + pos_u[0] * (mom_vl[2] + mom_xl[1])) + pr[0] * (neg_u[2] + neg_u[0] * (mom_vr[2] +  mom_xr[1]));
        ww[3] *= 0.5;
        m_gas.computePrimitiveValue(ww, pp);
        double mom_u[7], mom_v[6], mom_x[3];
        m_gas.getMomentComplete(pp[1], pp[3], 6, mom_u);
        m_gas.getMomentComplete(pp[2], pp[3], 5, mom_v);
        m_gas.getMomentXi(pp[3], mom_x);

        const double dx = m_mesh.cellSize();
        const double tau = m_gas.computeTau(pp[0], pp[3]);
        const double tau_p = m_gas.computePhysicalTau(pp[0], pp[3]);
        const double tau_n = tau + dt * std::abs(pl[0] * pr[3] - pl[3] * pr[0]) / (pl[0] * pr[3] + pl[3] * pr[0]);
        double wx[4], ax[4];
        for (int vi = 0; vi < 4; vi++)
        {
            wx[vi] = 0.5 * (wxl[vi] + wxr[vi]) + (wr[vi] - wl[vi]) / dx;
        }
        m_gas.getMicroslope(pp, wx, ax);

        double ugx[4], wt[4], at[4];
        m_gas.getMomentSlopePsi(mom_u, mom_v, mom_x, ax, 1, 0, 0, ugx);
        wt[0] = -pp[0] * ugx[0];
        wt[1] = -pp[0] * ugx[1];
        wt[2] = -pp[0] * ugx[2];
        wt[3] = -pp[0] * ugx[3];
        m_gas.getMicroslope(pp, wt, at);

        double flux_g0[4], flux_gx[4], flux_gt[4];
        m_gas.getMomentPsi(mom_u, mom_v, mom_x, 1, 0, 0, flux_g0);
        m_gas.getMomentSlopePsi(mom_u, mom_v, mom_x, ax, 2, 0, 0, flux_gx);
        m_gas.getMomentSlopePsi(mom_u, mom_v, mom_x, at, 1, 0, 0, flux_gt);


        double coef[3];
        collisionCoefficients(dt, tau_n, tau_p, coef);
        for (int vi = 0; vi < 4; vi++)
        {
            flux[vi] = (coef[0] * flux_g0[vi] + coef[1] * flux_gx[vi] + coef[2] * flux_gt[vi]) * pp[0];
        }
        if (fix_heatflux)
        {
            const double qs = (flux_gx[3] + flux_gt[3]) -
                              (flux_gx[2] + flux_gt[2]) * pp[2] -
                              (flux_gx[1] + flux_gt[1]) * pp[1];
            const double coef_pr = coef[0] * pp[0] * (1.0 - 1.0 / m_gas.getPr()) * tau_p;
            flux[3] += coef_pr * qs;
        }
        return tau_n;
    }

    void computeFaceFlux(const double dt)
    {
        const size_t ncells = m_mesh.numberCells();
        const double dx = m_mesh.cellSize();

        // compute collision flux across face
        const double hdx = 0.5 * dx;
        double wl[4], wr[4];
        for (size_t fi = 0; fi < ncells - 1; fi++)
        {
            bool pr_correct = true;
            const size_t lci = fi;
            const size_t rci = fi + 1;
            for (int vi = 0; vi < 4; vi++)
            {
                wl[vi] = m_cells[lci].m_ww[vi] + m_cells[lci].m_wx[vi] * hdx;
                wr[vi] = m_cells[rci].m_ww[vi] - m_cells[rci].m_wx[vi] * hdx;
            }
            if (lci == 0) {
                for (int vi = 0; vi < 4; vi++)
                {
                    wl[vi] = (m_cells[lci].m_ww[vi] + m_cells[rci].m_ww[vi]) * 0.5;
                    m_cells[lci].m_wx[vi] = (m_cells[rci].m_ww[vi] - m_cells[lci].m_ww[vi]) / dx;
                }
            }
            if (rci == ncells - 1)
            {
                for (int vi = 0; vi < 4; vi++)
                {
                    wr[vi] = (m_cells[lci].m_ww[vi] + m_cells[rci].m_ww[vi]) * 0.5;
                    m_cells[rci].m_wx[vi] = (m_cells[rci].m_ww[vi] - m_cells[lci].m_ww[vi]) / dx;
                }
            }
            if (lci == 0) {
                m_faces[fi].m_tau = computeCollisionFlux(wl, wl, m_cells[lci].m_wx, m_cells[lci].m_wx,
                                                         dt, m_faces[fi].m_flux_g0, pr_correct);
            }
            else if (rci == ncells - 1)
            {
                m_faces[fi].m_tau = computeCollisionFlux(wr, wr, m_cells[rci].m_wx, m_cells[rci].m_wx,
                                                         dt, m_faces[fi].m_flux_g0, pr_correct);
            }
            else
            {
                m_faces[fi].m_tau = computeCollisionFlux(wl, wr, m_cells[lci].m_wx, m_cells[rci].m_wx,
                                                         dt, m_faces[fi].m_flux_g0, pr_correct);
            }

            if (lci == 0 || rci == ncells-1) {
                static int nprints = 0;
                nprints++;
                if (nprints % 100 == 0)
                {
                    std::cout << "wall mass flux : " << m_faces[fi].m_flux_g0[0] << std::endl;
                }
                m_faces[fi].m_flux_g0[0] = 0.0; // no penetration wall
            }
        }

        double coef_l[2], coef_r[2];
        for (size_t ci = 1; ci < ncells-1; ci++)
        {
            const size_t lfi = (ci >= 1) ? ci - 1 : 0;
            const size_t rfi = std::min(ci, ncells - 2);
            const double tau_l = m_faces[lfi].m_tau;
            const double tau_r = m_faces[rfi].m_tau;
            transportCoefficients(dt, tau_l, coef_l);
            transportCoefficients(dt, tau_r, coef_r);
            computeTransportFlux(ci, coef_l, coef_r);
        }
        // left and right ghost cells
        transportCoefficients(dt, m_faces[0].m_tau, coef_r);
        computeTransportFluxGhost(0, coef_r);

        transportCoefficients(dt, m_faces[ncells-2].m_tau, coef_l);
        computeTransportFluxGhost(ncells-1, coef_l);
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
            for (int wi = 0; wi < 4; wi++)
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
        setBoundaryCondition();
        for (size_t ci = 1; ci < ncells-1; ci++)
        {
            for (int vi = 0; vi < 4; vi++)
            {
                //m_cells[ci].m_wx[vi] = vanLeer(m_cells[ci - 1].m_ww[vi], m_cells[ci].m_ww[vi], m_cells[ci + 1].m_ww[vi], dx);
                m_cells[ci].m_wx[vi] = centralDiff(m_cells[ci - 1].m_ww[vi], m_cells[ci].m_ww[vi], m_cells[ci + 1].m_ww[vi], dx);
            }
        }

        //-------------------
        // update micro var
        //-------------------
        double pp[4];
        for (size_t ci = 1; ci < ncells - 1; ci++)
        {
            m_gas.computePrimitiveValue(m_cells[ci].m_ww, pp);
            const double tau = m_gas.computeTau(pp[0], pp[3]);
            if (is_vel_dep)
            {
                m_vs.computeVelocityDependentTau(pp[1], pp[2], pp[3]);
            }

            // (1) update transport flux
            const size_t vnum = m_vs.getVelocityNumberY();
            const size_t unum = m_vs.getVelocityNumberX();
            for (size_t j = 0; j < vnum; j++)
            {
                const size_t kj = j * unum;
                for (size_t i = 0; i < unum; i++)
                {
                    const size_t k = kj + i;
                    m_cells[ci].m_ff[k] += m_cells[ci].m_df[k] * rdx;
                    m_cells[ci].m_hh[k] += m_cells[ci].m_dh[k] * rdx;
                }
            }
            // (2) update loss term
            double tmp_ww[4], tmp_pp[4];
            tmp_ww[0] = 0.0;
            tmp_ww[1] = 0.0;
            tmp_ww[2] = 0.0;
            tmp_ww[3] = 0.0;

            for (size_t j = 0; j < vnum; j++)
            {
                const size_t kj = j * unum;
                const double vk = m_vs.getVelocityY(j);
                const double vk2 = vk * vk;
                for (size_t i = 0; i < unum; i++)
                {
                    const size_t k = kj + i;
                    const double tau_s = m_vs.getTauScale(k) * tau;
                    const double coef_loss = tau_s / (tau_s + dt);
                    m_cells[ci].m_ff[k] *= coef_loss;
                    m_cells[ci].m_hh[k] *= coef_loss;
                }
            }
 
            // (2) compute equilibrium state
            if (is_maxwell)
            {
                m_vs.computeMaxwell(kdof, pp);
            }
            else
            {
                const double qx = m_cells[ci].m_qx;
                const double qy = m_cells[ci].m_qy;
                m_vs.computeShakhov(kdof, pr, qx, qy, pp);
            }

            // (3) update collisional distribution (gain term)
            const std::vector<double> &feq = m_vs.getDensityEquilibrium();
            const std::vector<double> &heq = m_vs.getEnergyEquilibrium();
            if (is_sample_slope && !is_dvm)
            {
                const double qx = m_cells[ci].m_qx;
                const double qy = m_cells[ci].m_qy;
                double aa[4];
                m_gas.getMicroslope(pp, m_cells[ci].m_wx, aa);
                m_vs.computeUpdatedEquilibrium(kdof, pr, qx, qy, pp, tau, dt, aa);
            }
            for (size_t j = 0; j < vnum; j++)
            {
                const size_t kj = j * unum;
                for (size_t i = 0; i < unum; i++)
                {
                    const size_t k = kj + i;
                    const double tau_s = m_vs.getTauScale(k) * tau;
                    const double coef_gain = dt / (tau_s + dt);
                    m_cells[ci].m_ff[k] += feq[k] * coef_gain;
                    m_cells[ci].m_hh[k] += heq[k] * coef_gain;
                }
            }
            // (4) update heat flux
            if (!is_maxwell)
            {
                m_vs.sumHeatflux(m_cells[ci].m_ff, m_cells[ci].m_hh, pp[1], pp[2], m_cells[ci].m_qx, m_cells[ci].m_qy);
            }
        }
        // compute residual
        m_residual[0] = 0.0;
        m_residual[1] = 0.0;
        m_residual[2] = 0.0;
        m_residual[3] = 0.0;
        for (size_t ci = 1; ci < ncells - 1; ci++)
        {
            m_residual[0] = std::max(m_residual[0], std::abs(m_cells[ci].m_dw[0]));
            m_residual[1] = std::max(m_residual[1], std::abs(m_cells[ci].m_dw[1]));
            m_residual[2] = std::max(m_residual[2], std::abs(m_cells[ci].m_dw[2]));
            m_residual[3] = std::max(m_residual[3], std::abs(m_cells[ci].m_dw[3]));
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
    double pl[4], pr[4];
    pl[0] = g_density_l;
    pl[1] = g_velocityX_l;
    pl[2] = g_velocityY_l;
    pl[3] = g_lambda_l;
    pr[0] = g_density_r;
    pr[1] = g_velocityX_r;
    pr[2] = g_velocityY_r;
    pr[3] = g_lambda_r;


    Solver solver(g_kdof, g_omega, g_pr, g_mu_ref, g_unum, g_vnum, g_umax,  g_vmax, g_xnum, g_xlength);
    solver.initialize(pl, pr);

    const double dt = solver.computeTimeStep();
    double residual = 1.0;
    int step = 0;
    while (residual > g_residual && step < g_end_steps)
    {
        if (step % g_output_steps == 0)
        {
            solver.dumpSolution(step);
            std::cout << " output at step " << step << std::endl;
        }
        solver.computeFaceFlux(dt);
        solver.updateSolution(dt);
        residual = solver.getResidual();
        if (step % 100 == 0)
        {
            std::cout << "step = " << std::setw(7) << step << ", dt = " << dt << ", tau = " << solver.getReferenceTau() << ", residual = " << residual << std::endl;
        }
        step++;
    }
    std::cout << "End at step = " << step << std::endl;
    solver.dumpSolution(step);
    std::cout << "-------------------------------------" << std::endl;

    return 0;
}
