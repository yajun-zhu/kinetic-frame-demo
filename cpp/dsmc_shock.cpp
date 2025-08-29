#include <cmath>
#include <iostream>
#include <vector>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <random>
#include <utility>

//========================
//  Global Setting
//========================

// physical space
const int g_xnum = 200;       // number of cells in computational domain
const double g_xlength = 1.0; // size of computational domain

// left state (upstream) of shock at Mach 5
const double g_density_l = 5.66891586E-6;
const double g_velocity_l = 1538.66925;
const double g_temperature_l = 273.0;
// right state (downstream) of shock at Mach 5
const double g_density_r = 2.024612807E-5;
const double g_velocity_r = 430.82739;
const double g_temperature_r = 2369.64;

// evolution
const int g_end_steps = 8000;
const int g_output_steps = 2000;
const int g_avr_step = 3000;

// gas (argon)
const double g_mass = 6.63E-26;     // molecular mass of argon
const double g_diameter = 4.17E-10; // diameter of argon gas
const double g_kB = 1.38065E-23;    // Boltzmann constant
const double g_omega = 0.81;        // temperature index for power law
const double g_Tref = 273;          // reference temperature
const double g_kn = 0.02;           // global Knudsen number
const double g_kdof = 2.0;          // internal degree of freedoms, i.e, translational ones v and w

// some calculations
const double g_beta = (5.0 - 2.0 * g_omega) * (7.0 - 2.0 * g_omega) / 7.5;
const double g_sqrtQ = sqrt(g_kB * g_mass * g_Tref * M_PI);
const double g_muRef = g_sqrtQ / (g_beta * M_PI * g_diameter * g_diameter);
const double g_mfp = g_kn * g_xlength;
const double g_nd = g_beta * g_muRef / (sqrt(2.0) * g_sqrtQ * g_mfp);
const double g_tau = g_muRef / (g_nd * g_kB * g_Tref);

// simulation particles
const int g_nppc = 2000;                           // number of particles per cell
const double g_particle_dw = g_density_l / g_nppc; // mass density per particle, valid only for uniform mesh

// non-dimensionalization
const double g_density_ref = g_density_l;
const double g_temperature_ref = g_temperature_l;
const double g_velocity_ref = sqrt(2.0 * g_kB * g_temperature_ref / g_mass);

class Random
{
    double m_rgas;
    std::mt19937 m_engine;
    std::uniform_real_distribution<double> m_uniform_real_dist;
    std::normal_distribution<double> m_normal_dist;

public:
    Random(unsigned int seed = std::random_device{}()) : m_rgas(g_kB / g_mass), m_engine(seed),
                                                         m_uniform_real_dist(0.0, 1.0),
                                                         m_normal_dist(0.0, 1.0)
    {
    }

    double uniform() { return m_uniform_real_dist(m_engine); }

    std::pair<size_t, size_t> generate_uniform_pair(const size_t number)
    {
        int i = -1;
        do
        {
            i = static_cast<int>(m_uniform_real_dist(m_engine) * number);
        } while (i < 0 || i >= number);
        int j = -1;
        do
        {
            j = static_cast<int>(m_uniform_real_dist(m_engine) * (number - 1));
        } while (j < 0 || j >= number - 1);

        j = (i + 1 + j) % number;
        return std::make_pair(i, j);
    }

    double gaussian() { return m_normal_dist(m_engine); }

    double gaussian(const double ux, const double temp) { return ux + sqrt(m_rgas * temp) * m_normal_dist(m_engine); }
};

struct Cell
{
    double m_ww[3];        ///< conservative flow variables
    double m_aw[3];        ///< averaged conservative flow variables
    double m_remainder;    ///< remainder of DSMC collisions
    double m_max_sigmaTcr; ///< maximum value of (sigmaT * cr) for acceptance-rejection method
    size_t m_number;       ///< number of particles
    std::vector<int> m_particles;

    void init(const size_t nppc)
    {
        m_remainder = 0.0;
        m_number = 0;
        m_particles.resize(nppc);
    }
    void emptyParticles() { m_number = 0; }
    void addParticleIndex(const size_t pi) {
        const size_t size = m_particles.size();
        if (m_number >= size - 1) {
            m_particles.resize(size * 3 / 2);
        }
        m_particles[m_number] = pi;
        m_number++;
    }
};

class Particle
{
public:
    bool m_deleted;       ///< flag to indicate particle's status
    size_t m_cell_id;     ///< cell index
    double m_location;    ///< location in physical space
    double m_velocity[3]; ///< micro velocity

public:
    Particle() : m_deleted(false) {}

    Particle(const Particle& particle)
    {
        m_deleted = particle.m_deleted;
        m_cell_id = particle.m_cell_id;
        m_location = particle.m_location;
        m_velocity[0] = particle.m_velocity[0];
        m_velocity[1] = particle.m_velocity[1];
        m_velocity[2] = particle.m_velocity[2];
    }
    Particle(const size_t cid, const double x, const double v[])
    {
        m_deleted = false;
        m_cell_id = cid;
        m_location = x;
        m_velocity[0] = v[0];
        m_velocity[1] = v[1];
        m_velocity[2] = v[2];
    }
};

class Cloud {
    //
    size_t m_average_step;
    // cell
    size_t m_ncells;
    double m_length;
    double m_dx;
    double m_x_start;
    // io
    double m_left_mass;
    double m_right_mass;
    // rand
    Random m_rand;
    // particle
    double m_rgas;
    size_t m_num_collisions;
    size_t m_num_particles;
    size_t m_capacity;
    Cell *m_cell;
    Particle *m_pool;

    double computeRelativeSpeed(const double v1[3], const double v2[3])
    {
        double dv[3];
        dv[0] = v1[0] - v2[0];
        dv[1] = v1[1] - v2[1];
        dv[2] = v1[2] - v2[2];
        return sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
    }
    double sigmaTcR(const double cr)
    {
        if (cr > 1.0E-10)
        {
            const double d = g_diameter;
            const double mr = 0.5 * g_mass;
            double sigmaT = M_PI * d * d * pow(2.0 * g_kB * g_Tref / (mr * cr * cr), g_omega - 0.5) /
                            exp(lgamma(2.5 - g_omega));
            return sigmaT * cr;
        }
        else
        {
            return 0.0;
        }
    }

    void collide(double preV1[3], double preV2[3],
                 double posV1[3], double posV2[3])
    {
        double um[3];
        for (int dms = 0; dms < 3; dms++)
        {
            um[dms] = 0.5 * (preV1[dms] + preV2[dms]);
        }
        double cr = computeRelativeSpeed(preV1, preV2);
        double cosTheta = m_rand.uniform() * 2.0 - 1.0;
        double sinTheta = sqrt(1.0 - cosTheta * cosTheta);
        double phi = m_rand.uniform() * 2.0 * M_PI;
        double up[3];
        up[0] = cr * cosTheta;
        up[1] = cr * sinTheta * cos(phi);
        up[2] = cr * sinTheta * sin(phi);
        for (int dms = 0; dms < 3; dms++)
        {
            posV1[dms] = um[dms] + up[dms] * 0.5;
            posV2[dms] = um[dms] - up[dms] * 0.5;
        }
    }

    void computeNormalizedPrimitiveValue(const double ww[], double pp[]) const
    {
        pp[0] = ww[0] / g_density_ref;
        pp[1] = ww[1] / ww[0] / g_velocity_ref;
        pp[2] = (ww[2] * ww[0] * 2.0 - ww[1] * ww[1]) / ((g_kdof + 1) * ww[0] * ww[0]) / m_rgas / g_temperature_ref;
    }

    double positive_u_maxwellian_velocity(const double ux, const double lmd)
    {
        double one_sqrt_lmd = 1.0 / sqrt(lmd);
        double tmp = sqrt(M_PI * lmd);
        double sep[2];
        sep[0] = 1.0;
        sep[1] = 1.0 + ux * tmp;
        double mod = exp(-lmd * ux * ux) + ux * tmp * erfc(-ux * sqrt(lmd));
        sep[0] /= mod;
        sep[1] /= mod;
        double vel_s = 0.0;
        double eps = m_rand.uniform();
        if (eps < sep[0])
        {
            /* a region particles */
            double r1 = m_rand.uniform();
            double speed_nm = sqrt(-log(r1)) * one_sqrt_lmd;
            vel_s = speed_nm + ux;
        }
        else if (eps < sep[1])
        {
            /* b region particles */
            double r1 = m_rand.uniform();
            double r2 = m_rand.uniform();
            double speed_nm = sin(M_PI * r2) * sqrt(-log(r1)) * one_sqrt_lmd;
            vel_s = speed_nm + ux;
        }
        else
        {
            /* c region particles */
            bool run = true;
            do
            {
                /* acceptance-rejection */
                double r1 = m_rand.uniform();
                double us = r1 * ux;
                double du = us - ux;
                double accepted_limit = r1 * exp(-lmd * du * du);
                double r2 = m_rand.uniform();
                if (r2 <= accepted_limit)
                {
                    vel_s = us;
                    run = false;
                }
            } while (run);
        }
        return vel_s;
    }

    double negative_u_maxwellian_velocity(const double ux, const double lmd)
    {
        // ux is negative, return value is positive
        double one_sqrt_lmd = 1.0 / sqrt(lmd);
        double lmd_u2 = lmd * ux * ux;
        double exp_term = exp(-lmd_u2);
        double vel_s;
        bool run = true;
        do
        {
            /* acceptance-rejection */
            double r0 = exp_term * m_rand.uniform();
            double speed = sqrt(-log(r0)) * one_sqrt_lmd;
            double us = speed + ux;
            double r1 = m_rand.uniform();
            if (r1 < us / speed)
            {
                vel_s = us;
                run = false;
            }
        } while (run);
        return vel_s;
    }

public:
    Cloud(const size_t ncells, const double length, const size_t capacity) : m_average_step(0),
                                                                             m_ncells(ncells),
                                                                             m_length(length),
                                                                             m_dx(length / ncells),
                                                                             m_x_start(0.0),
                                                                             m_left_mass(0.0),
                                                                             m_right_mass(0.0),
                                                                             m_rand(),
                                                                             m_rgas(g_kB / g_mass),
                                                                             m_num_particles(0),
                                                                             m_capacity(capacity)
    {
        m_cell = new Cell[ncells];
        for (size_t i = 0; i < ncells; i++) {
        }

        m_pool = new Particle[capacity];
        std::cout << "Physical Space : xnum   = " << m_ncells << std::endl;
        std::cout << "                 length = " << m_length << std::endl;
        std::cout << "                 dx     = " << m_dx << std::endl;
        std::cout << "----------------------------------------" << std::endl;
    }
    std::ostringstream info()
    {
        std::ostringstream oss;
        oss << " cloud: particles = " << m_num_particles
            << ", collision " << m_num_collisions
            << ", left mass " << m_left_mass
            << ", right mass " << m_right_mass
            << ", avr step = " << m_average_step;
        return oss;
    }

    double getTimeStep()
    {
        const double speed_l = g_velocity_l + 7 * sqrt(m_rgas * g_temperature_l);
        const double speed_r = g_velocity_r + 7 * sqrt(m_rgas * g_temperature_r);
        return 0.5 * m_dx / std::max(speed_l, speed_r);
    }
    void setLeftPosition(const double x0)
    {
        m_x_start = x0;
        std::cout << "Physical Space : [" << m_x_start << ", " << m_x_start + m_length << "]" << std::endl;
        std::cout << "----------------------------------------" << std::endl;
    }
    void check()
    {
        if (m_num_particles >= m_capacity)
        {
            // reallocate memory
            m_capacity *= (3 / 2);
            Particle *tmp = new Particle[m_capacity];
            for (size_t i = 0; i < m_num_particles; i++)
            {
                tmp[i] = m_pool[i];
            }
            delete[] m_pool;
            m_pool = tmp;
        }
    }
    void addParticle(const Particle &particle)
    {
        check();
        m_pool[m_num_particles] = particle;
        m_num_particles++;
    }
    void addParticle(const size_t cid, const double velocity, const double temperature, const size_t num = 1)
    {
        const double cell_x_left = m_x_start + cid * m_dx;
        Particle p;
        p.m_deleted = false;
        p.m_cell_id = cid;
        double cx, cy, cz;
        for (size_t i = 0; i < num; i++) {
            if (i % 2 == 0) {
                cx = m_rand.gaussian(0.0, temperature);
                cy = m_rand.gaussian(0.0, temperature);
                cz = m_rand.gaussian(0.0, temperature);
            }
            else
            {
                cx = -cx;
                cy = -cy;
                cz = -cz;
            }
            p.m_velocity[0] = cx + velocity;
            p.m_velocity[1] = cy;
            p.m_velocity[2] = cz;
            p.m_location = cell_x_left + m_dx * m_rand.uniform();
            addParticle(p);
        }
    }

    bool addInletParticle(const double dt, const double velocity, const double temperature)
    {
        const double lambda = 0.5 / (m_rgas * temperature);
        const double ux = positive_u_maxwellian_velocity(velocity, lambda);
        const double x = m_x_start + ux * dt * m_rand.uniform();
        if (x <= m_x_start || x >= m_x_start + m_length)
        {
            return false;
        }
        else
        {
            static int counter = 0;
            static double uy;
            static double uz;
            if (counter % 2 == 0) {
                uy = m_rand.gaussian(0.0, temperature);
                uz = m_rand.gaussian(0.0, temperature);
            }
            else
            {
                uy = -uy;
                uz = -uz;
            }
            counter++;

            Particle p;
            p.m_deleted = false;
            p.m_cell_id = static_cast<size_t>((x - m_x_start) / m_dx);
            p.m_location = x;
            p.m_velocity[0] = ux;
            p.m_velocity[1] = uy;
            p.m_velocity[2] = uz;
            addParticle(p);
            return true;
        }
    }

    bool addOutletParticle(const double dt, const double velocity, const double temperature)
    {
        const double lambda = 0.5 / (m_rgas * temperature);
        const double ux = -negative_u_maxwellian_velocity(-velocity, lambda);
        const double x = m_x_start + m_length + ux * dt * m_rand.uniform();
        if (x <= m_x_start || x >= m_x_start + m_length)
        {
            return false;
        }
        else
        {
            static int counter = 0;
            static double uy;
            static double uz;
            if (counter % 2 == 0) {
                uy = m_rand.gaussian(0.0, temperature);
                uz = m_rand.gaussian(0.0, temperature);
            }
            else
            {
                uy = -uy;
                uz = -uz;
            }
            counter++;

            Particle p;
            p.m_deleted = false;
            p.m_cell_id = static_cast<size_t>((x - m_x_start) / m_dx);
            p.m_location = x;
            p.m_velocity[0] = ux;
            p.m_velocity[1] = uy;
            p.m_velocity[2] = uz;
            addParticle(p);
            return true;
        }
    }

    void deleteParticle(const size_t index)
    {
        m_pool[index].m_deleted = true;
        // do not change m_num_particles
    }
    void compressCloud()
    {
        size_t tail = m_num_particles >= 1 ? m_num_particles - 1 : 0;
        for (size_t i = 0; i < tail; i++) {
            if (m_pool[i].m_deleted) {
                bool not_found = true;
                size_t j = tail;
                do
                {
                    if (!m_pool[j].m_deleted) {
                        m_pool[i] = m_pool[j];
                        tail = j - 1;
                        m_num_particles -= 1;
                        not_found = false;
                    }
                } while (not_found);
            }
        }
    }

    void move(const double dt)
    {
        for (size_t i = 0; i < m_num_particles; i++)
        {
            if (!m_pool[i].m_deleted) {
                const double location = m_pool[i].m_velocity[0] * dt + m_pool[i].m_location;
                if (location >= m_x_start + m_length || location <= m_x_start) {
                    deleteParticle(i);
                }
                else
                {
                    const size_t index = static_cast<size_t>((location - m_x_start) / m_dx);
                    m_pool[i].m_cell_id = index;
                    m_pool[i].m_location = location;
                }
            }
        }
    }

    void insertParticleIO(const double dt) {
        // inlet
        const double ul = g_velocity_l;
        double uref = sqrt(2.0 * m_rgas * g_temperature_l);
        double u0 = ul / uref;
        const double flux_left = 0.5 * (erfc(-u0) * u0 + exp(-u0 * u0) /sqrt(M_PI)) * uref * g_density_l * dt / m_dx;
        const double mass_left = flux_left + m_left_mass;
        const int num_left = static_cast<int>(mass_left / g_particle_dw);
        int n_sampled = 0;
        for (int i = 0; i < num_left; i++) {
            if(addInletParticle(dt, ul, g_temperature_l)) {
                n_sampled++;
            }
        }
        m_left_mass = mass_left - g_particle_dw * n_sampled;

        // outlet
        const double ur = -g_velocity_r;
        uref = sqrt(2.0 * m_rgas * g_temperature_r);
        u0 = ur / uref;
        const double flux_right = 0.5 * (erfc(-u0) * u0 + exp(-u0 * u0) /sqrt(M_PI)) * uref * g_density_r * dt / m_dx;
        const double mass_right = flux_right + m_right_mass;
        const int num_right = static_cast<int>(mass_right / g_particle_dw);
        n_sampled = 0;
        for (int i = 0; i < num_right; i++) {
            if(addOutletParticle(dt, g_velocity_r, g_temperature_r)) {
                n_sampled++;
            }
        }
        m_right_mass = mass_right - g_particle_dw * n_sampled;
    }
    void buildCellParticleList(const bool do_average)
    {
        for (size_t i = 0; i < m_ncells; i++) {
            m_cell[i].m_ww[0] = 0.0;
            m_cell[i].m_ww[1] = 0.0;
            m_cell[i].m_ww[2] = 0.0;
            m_cell[i].emptyParticles();
        }
        for (size_t i = 0; i < m_num_particles; i++)
        {
            if (!m_pool[i].m_deleted) {
                const size_t cid = m_pool[i].m_cell_id;
                const double ux =  m_pool[i].m_velocity[0];
                const double uy =  m_pool[i].m_velocity[1];
                const double uz =  m_pool[i].m_velocity[2];
                m_cell[cid].m_ww[0] += g_particle_dw;
                m_cell[cid].m_ww[1] += g_particle_dw * ux;
                m_cell[cid].m_ww[2] += g_particle_dw * 0.5 * (ux * ux + uy * uy + uz * uz);
                m_cell[cid].addParticleIndex(i);
            }
        }
        if (do_average)
        {
            for (size_t i = 0; i < m_ncells; i++)
            {
                m_cell[i].m_aw[0] += m_cell[i].m_ww[0];
                m_cell[i].m_aw[1] += m_cell[i].m_ww[1];
                m_cell[i].m_aw[2] += m_cell[i].m_ww[2];
            }
            m_average_step++;
        }
    }

    void collisionDSMC(const double dt)
    {
        m_num_collisions = 0;
        for (size_t ci = 0; ci < m_ncells; ci++)
        {
            const int nC = m_cell[ci].m_number;
            const double nden = m_cell[ci].m_ww[0] / g_mass;
            const double sigmaTcRmax = m_cell[ci].m_max_sigmaTcr;
            const double requiredPairs = m_cell[ci].m_remainder + 0.5 * (nC - 1) * nden * sigmaTcRmax * dt;

            int nCandidates = static_cast<int>(requiredPairs);
            m_cell[ci].m_remainder = requiredPairs - nCandidates;

            m_num_collisions += nCandidates;

            for (int i = 0; i < nCandidates; i++)
            {
                std::pair<size_t, size_t> pair = m_rand.generate_uniform_pair(nC);
                const size_t ni = m_cell[ci].m_particles[pair.first];
                const size_t nj = m_cell[ci].m_particles[pair.second];
                const double cr = computeRelativeSpeed(m_pool[ni].m_velocity, m_pool[nj].m_velocity);
                const double Ucs = sigmaTcR(cr);
                if (Ucs > sigmaTcRmax)
                {
                    m_cell[ci].m_max_sigmaTcr = Ucs;
                }
                if (m_rand.uniform() < Ucs / sigmaTcRmax)
                {
                    double posV1[3], posV2[3];
                    collide(m_pool[ni].m_velocity, m_pool[nj].m_velocity, posV1, posV2);
                    // change both velocities
                    for (int dms = 0; dms < 3; dms++)
                    {
                        m_pool[ni].m_velocity[dms] = posV1[dms];
                        m_pool[nj].m_velocity[dms] = posV2[dms];
                    }
                }
            }
        }
    }

    void init()
    {
        const size_t mid = m_ncells / 2;
        const size_t left_num = static_cast<size_t> (g_density_l / g_particle_dw);
        const size_t right_num = static_cast<size_t> (g_density_r / g_particle_dw);
        const double sigmaTcRmax_left = sigmaTcR(7.0 * sqrt(m_rgas * g_temperature_l));
        const double sigmaTcRmax_right = sigmaTcR(7.0 * sqrt(m_rgas * g_temperature_r));
        for (size_t i = 0; i < mid; i++) {
            m_cell[i].init(g_nppc * 4);
            m_cell[i].m_max_sigmaTcr = sigmaTcRmax_left;
            this->addParticle(i, g_velocity_l, g_temperature_l, left_num);
        }
        for (size_t i = mid; i < m_ncells; i++) {
            m_cell[i].init(g_nppc * 6);
            m_cell[i].m_max_sigmaTcr = sigmaTcRmax_right;
            this->addParticle(i, g_velocity_r, g_temperature_r, right_num);
        }
    }

    int dumpSolution(const int step = 0)
    {
        std::stringstream filename_stream;
        filename_stream << "solution/dsmc-" << std::setw(6) << std::setfill('0') << step << ".csv";
        std::string filename = filename_stream.str();

        // Open the file for writing.
        std::ofstream outfile(filename);

        // Check if the file was opened successfully.
        if (!outfile.is_open())
        {
            std::cerr << "Error opening file: " << filename << std::endl;
            return 1; // Indicate an error
        }

        outfile << "x,Density,Velocity,Temperature\n";
        const size_t ncells = m_ncells;
        double pp[3];
        for (size_t i = 0; i < ncells; i++)
        {
            computeNormalizedPrimitiveValue(m_cell[i].m_ww, pp);
            const double x = m_x_start + (i + 0.5) * m_dx;
            outfile << x << ", "
                    << pp[0] << ", "
                    << pp[1] << ", "
                    << pp[2] << std::endl;
        }
        outfile.close();
        return 0;
    }
    int dumpAveragedSolution()
    {
        std::stringstream filename_stream;
        filename_stream << "solution/dsmc.csv";
        std::string filename = filename_stream.str();

        // Open the file for writing.
        std::ofstream outfile(filename);

        // Check if the file was opened successfully.
        if (!outfile.is_open())
        {
            std::cerr << "Error opening file: " << filename << std::endl;
            return 1; // Indicate an error
        }

        outfile << "x,Density,Velocity,Temperature\n";
        const size_t ncells = m_ncells;
        double pp[3];
        for (size_t i = 0; i < ncells; i++)
        {
            computeNormalizedPrimitiveValue(m_cell[i].m_aw, pp);
            const double x = m_x_start + (i + 0.5) * m_dx;
            outfile << x << ", "
                    << pp[0] / m_average_step << ", "
                    << pp[1] << ", "
                    << pp[2] << std::endl;
        }
        outfile.close();
        return 0;
    }
};

int main()
{
    // unit_test();
    // return 0;
    Cloud cloud(g_xnum, g_xlength, g_xnum * g_nppc * 5);
    cloud.init();
    const double dt = cloud.getTimeStep();

    int step = 0;
    while (step < g_end_steps)
    {
        cloud.move(dt);
        cloud.insertParticleIO(dt);
        cloud.buildCellParticleList((step > g_avr_step));
        cloud.collisionDSMC(dt);
        cloud.compressCloud();
        step++;
        std::cout << " step = " << step << cloud.info().str() <<  std::endl;
        if (step % g_output_steps == 0)
        {
            cloud.dumpSolution(step);
            std::cout << " output at step " << step << std::endl;
        }
    }
    cloud.dumpAveragedSolution();

    return 0;
}
