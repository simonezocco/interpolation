#include "Interpolation/ogata.hh"
#include <iostream> // for std::cerr
#include <sstream>  // for std::ostringstream


namespace Ogata
{

//  m-th zeros of J_nu
//  first four terms of Mcmahon asymptotic expansion
double mcmahon_zero(double nu, size_t m)
{
    if (m == 0) throw std::invalid_argument("mcmahon_zero: m starts from 1");
    if (nu < 0.) throw std::invalid_argument("mcmahon_zero: nu must be >= 0");

    double mu = 4 * nu * nu;
    double a = M_PI * ( m + nu / 2. - 1. / 4.);
    double b = 8 * a;

    double zero = a - (mu - 1) / b - 4 * (mu - 1) * (7 * mu - 31)/(3*b*b*b) - 
                  32 * (mu - 1) * (83 * mu * mu - 982 * mu + 3779) / ( 15 * std::pow(b,5));
    
    return zero;
}

double bessel_j_zero(double nu, size_t m)
{
    double x = mcmahon_zero ( nu, m );

    for (size_t i = 0; i < 5; i++) {
        const double Jnu  = std::cyl_bessel_j(nu, x);
        const double der_Jnu = ( nu / x ) * Jnu - std::cyl_bessel_j(nu + 1., x);
        const double delta = Jnu / der_Jnu;
        x -= delta;
        //  delta = x_k - x_(k+1)  convergence criterion, 1.e-12, the test gives 1.7e-14 as the worst noise under 1000 zeros
        if (std::abs(delta) < 1.e-12 * x)   return x;
    }
    
    
    std::cerr << "[Ogata::bessel_j_zero]: Newton did not converge for nu = "
          << nu << ", m = " << m << "\n";

return x;
}

std::vector<double> bessel_j_zeros(double nu, size_t n)
{
    std::vector<double> zeros;

    for ( size_t i = 0; i < n; i++ ){

        zeros.push_back(bessel_j_zero(nu, i + 1));
    }

    return zeros;
}

//  Integrator

double Integrator::psi(double t) const{

    double psi = t * std::tanh( M_PI / 2 * std::sinh(t));

    return psi;
}

// psi_prime returns Nan already with t = 6.1175, from the graph it's asymptotic to 1, for t = 3 | psi'(3) - 1 | /sim 1.e-12
double Integrator::psi_prime(double t) const{

    if (t >= 6.) return 1.;

    double psi_prime = ( M_PI * t * std::cosh(t) + std::sinh(  M_PI * std::sinh(t)) ) /
                    (  1. + std::cosh(M_PI * std::sinh(t)) );

    return psi_prime;
}

// i-th tabulated zero of J_nu from the vectors in ogata.hh
//static private for this .cc
static double tabulated_zero(double nu, size_t i)
{
    if (i >= std::size(J0_zero)){
        throw std::invalid_argument("tabulated_zero: only 1000 zeros are tabulated for each nu");
    }

    if (nu == 0.) return J0_zero[i];

    if (nu == 1.) return J1_zero[i];

    //all other cases
    throw std::invalid_argument("tabulated_zero: zeros tabulated only for nu = 0, 1");
}

void Integrator::tabulate(size_t n_zeros, Source s){

    if (n_zeros == 0)   throw std::invalid_argument("[Ogata::tabulate] n_zeros must be > 0");

    //With vector better use resize + v[i]= OR reserve + push_back to avoid reallocation after first guess allocated memory is full
    _zeros.resize(n_zeros);
    _nodes.resize(n_zeros);
    _weights.resize(n_zeros);

    for (size_t i = 0; i < n_zeros; i++) {

        // xi_n: zero of J_nu (in bessel_j_zero m starts from 1)
        const double xi = (s == Source::tabulated) ? tabulated_zero(_nu, i) : bessel_j_zero(_nu, i + 1);

        const double t  = _h * xi / M_PI;

        // NODES z_n = pi/h psi( h xi_n / pi)
        const double z  = M_PI / _h * psi(t);

        // w_n = pi  Y_nu(xi_n) / J_(nu+1)(xi_n) * J_nu(z_n) * psi'( h xi_n / pi )
        const double Y    = std::cyl_neumann(_nu, xi);
        const double J1   = std::cyl_bessel_j(_nu + 1., xi);
        const double Jnu   = std::cyl_bessel_j(_nu, z);
        const double der_psi = psi_prime(t);
        const double weight    = M_PI * Y / J1 * Jnu * der_psi;

        if (!std::isfinite(z) || !std::isfinite(weight) ) {

            //stream like cout that write in memory
            std::ostringstream msg;
            msg << "[Ogata::tabulate] non-finite node or weight at node " << i << ": xi = " << xi<< ", t = " << t
                << ", z = "<< z << ", psi'(t) = "<< der_psi << ", Y_nu(xi) = " << Y << ", J_nu+1(xi) = " << J1
                << ", J_nu(z) = " << Jnu << ", weight = "<< weight;

            std::string err = msg.str();
            throw std::runtime_error(err);

        }

        _zeros[i]   = xi;
        _nodes[i]   = z;
        _weights[i] = weight;
    }


}


    double Integrator::integrate(const std::function<double(double)>& fnc, double y, double eps) const
    {

        double res = 0.;

        if( y <= 0) throw std::invalid_argument("[Ogata::integrate]: y must be > 0 as the formula uses x/y = b transformation");

        for (size_t i = 0; i < _zeros.size(); i++){

            const double value = fnc(_nodes[i] / y) * _weights[i] / y;
            
            if (i > 10 && std::abs(value) < eps * std::abs(res)) break;

            res += value;
        }

        return res;
    }


double Integrator::partial_sum(const std::function<double(double)>& fnc, size_t n_zeros, double y) const
{
        
    if (y <= 0.) throw std::invalid_argument("[Ogata::partial_sum] y must be > 0 as the formula uses x/y = b transformation");
        
    if (n_zeros > _nodes.size()) {
        throw std::invalid_argument("[Ogata::partial_sum] n_zeros = " + std::to_string(n_zeros)
                                    + " but the integrator has only " + std::to_string(_nodes.size()) + " tabulated nodes");
    }

    double res = 0.;
        
    for (size_t i = 0; i < n_zeros; i++) {

        res += fnc(_nodes[i] / y ) * _weights[i] / y;

    }

    return res;
}


double Integrator::err_trunc(const std::function<double(double)>& fnc, double y) const
{

    // E_trunc = |S_N - S_(N/2)|
    return std::abs(partial_sum(fnc, _nodes.size(), y) - partial_sum(fnc, _nodes.size() / 2, y));

}



double Integrator::err_disc(const std::function<double(double)>& fnc, double y, double toll_rel, double toll_abs) const
{
    
    const size_t N = _nodes.size();

    Integrator I2(_h / 2., N, _nu);

    const double Sum  = partial_sum(fnc, N, y);
    const double Sum_2 = I2.partial_sum(fnc, N, y);

    const double trunc_err_finer = I2.err_trunc(fnc, y);

    // the error estimate has only the discretization part only if the h/2 sum has converged with N nodes
    if (trunc_err_finer > std::fmax(toll_abs, toll_rel * std::abs(Sum_2))) {

        std::cerr << "[Ogata::err_disc]: the h/2 sum has not converged in N E_trunc = "
                  << trunc_err_finer << " > max ( toll_rel * |S(h/2,N)| = " << toll_rel * std::abs(Sum_2) << ", toll_abs = " << toll_abs <<" )"
                  << ", estimate does not represent the discretization error but have a truncation error component not negligable \n";
    }

    // E_disc = |S_N(h) - S_N(h/2)|
    return std::abs(Sum - Sum_2);
}


//  Adaptive Integrator

AdaptiveIntegrator::AdaptiveIntegrator(double nu, double toll_rel, double toll_abs, double h0, size_t N0, size_t max_nodes): _nu(nu), _toll_rel(toll_rel),
                                        _toll_abs(toll_abs), _h0(h0), _N0(N0), _max_nodes(max_nodes){

    if (nu < 0.)    throw std::invalid_argument("[Ogata::AdaptiveIntegrator] nu must be >= 0");

    if (toll_rel <= 0. || toll_abs <= 0.)   throw std::invalid_argument("[Ogata::AdaptiveIntegrator] tolerances must be > 0");

    if (h0 <= 0.)   throw std::invalid_argument("[Ogata::AdaptiveIntegrator] h0 must be > 0");

    if (N0 <= 1)    throw std::invalid_argument("[Ogata::AdaptiveIntegrator] N0 must be at least 2 as the err_trunc compares N with N/2 rules");

    if (max_nodes < N0) throw std::invalid_argument("[Ogata::AdaptiveIntegrator] max_nodes must be >= N0");

}


AdaptiveIntegrator::Result AdaptiveIntegrator::integrate(const std::function<double(double)>& fnc, double y) const
{
    
    //as in Gauss Kronrod max(toll_abs, toll_rel * I)
    auto tolerance = [this](double I) { 
        return std::fmax(_toll_abs, _toll_rel * std::abs(I));
    };

    double h = _h0;
    size_t N = _N0;

    double Int_2 = 0.;
    double err_trunc_2 = 0;
    double Int = 0.;
    double err_trunc = 0;
    double err_disc = NAN;

    while( N <= _max_nodes) {
        
        const Integrator I(h, N, _nu);
        const Integrator I_2(h / 2, N, _nu);

        err_trunc = I.err_trunc(fnc, y);
        err_trunc_2 = I_2.err_trunc(fnc, y);

        Int_2 = I_2.partial_sum(fnc, N, y);
        Int = I.partial_sum(fnc, N, y);


        if ( err_trunc > tolerance(Int) || err_trunc_2 > tolerance(Int_2) ){
            N *= 2;
            continue;
        }

        err_disc = std::abs( Int_2 - Int);

        //TODO: here there should be a warning of sort to not half h indefinitely, given N
        if ( err_disc > tolerance(Int_2) ){
            h/=2;
            continue;
        }

        return Result{Int_2, err_trunc_2, err_disc};


    }
    
    // E_discr = nan in the message means that the h vs h/2 comparison was never reached
    //if N > _max_nodes, last N used for the results is N/2
    std::ostringstream msg;
    msg << "[Ogata::AdaptiveIntegrator]: truncation tolerance not reached at h = " << h
            << " N = " << N/2 << " with max_nodes = " << _max_nodes <<" Integral = " << Int_2 << " E_trunc = "
            << err_trunc_2 << " E_discr = " << err_disc;

    std::string err = msg.str();
    throw std::runtime_error(err);

    return Result{Int_2, err_trunc_2, err_disc};

}

} // namespace Ogata