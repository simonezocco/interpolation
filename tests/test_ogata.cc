#include <Interpolation/interpolation.hh>
#include <iostream>
int main()
{

    bool ok = true;

    // Ogata integration with J0 with computed and tabulated zeros
   {
      auto fnc = [](double b) {
         return b * exp(-b * b / 2.) / 2.;
      };

      Ogata::Integrator integrator;


      double I1 = integrator.integrate(fnc, 1., 1.0e-10);
      double I2 = integrator.integrate(fnc, 2., 1.0e-10);
      std::cout <<"Abs Err with Integrator[computed zeros, y = 1.] = " << std::abs(I1 - 0.3032653298563167) << std::endl;
      std::cout <<"Abs Err with Integrator[computed zeros, y = 2.] = " << std::abs(I2 - 0.06766764161830635) << std::endl;

        if (std::abs(I1 - 0.3032653298563167 ) > 1.e-10){
        std::cout << "FAIL: g(1) with computed zeros differs from the exact values by more than 1e-10\n";
        ok = false;
      }

      if (std::abs(I2 - 0.06766764161830635 )> 1.e-10){
        std::cout << "FAIL: g(2) with computed zeros differs from the exact values by more than 1e-10\n";
        ok = false;
      }

      Ogata::Integrator integrator2(1.e-3, 1000, 0., Ogata::Source::tabulated);

      double I_1 = integrator2.integrate(fnc, 1., 1.0e-10);
      double I_2 = integrator2.integrate(fnc, 2., 1.0e-10);
      std::cout <<"Abs Err with Integrator[tabulated zeros, y = 1.] = " << std::abs(I_1 - 0.3032653298563167) << std::endl;
      std::cout <<"Abs Err with Integrator[tabulated zeros, y = 2.] = " << std::abs(I_2 - 0.06766764161830635) << std::endl;

      if (std::abs(I_1 - 0.3032653298563167 ) > 1.e-10){
        std::cout << "FAIL: g(1) with tabulated zeros differs from the exact values by more than 1e-10\n";
        ok = false;
      }

      if (std::abs(I_2 - 0.06766764161830635 )> 1.e-10){
        std::cout << "FAIL: g(2) with tabulated zeros differs from the exact values by more than 1e-10\n";
        ok = false;
      }
   }

    {

        auto fnc = [](double b) { return b * std::exp(-b * b / 2.) / 2.; };
        
        double exact_value[2] = {0.3032653298563167, 0.06766764161830635};

        size_t N = 500;

        Ogata::Integrator integrator(1.e-2, N);

        // y too high gives values of g(y) \sim 0 so the absolute errors are close to the double precision
        std::vector<double> ys = { 1., 2.};

        for(int i = 0; i < 2; i++){

            double y = ys[i];
            double exact = exact_value[i];

            // Integration with sum over all nodes N
            double S = integrator.partial_sum(fnc, N, y);

            double true_err = std::abs(S - exact);

            double disc_err = integrator.err_disc(fnc, y);
            double trunc_err = integrator.err_trunc(fnc, y);
            double err_estimate = disc_err + trunc_err;

            std::cout << "h = 1e-2, N = 500, y = "<< y <<" true error = " << true_err << "   err_disc = " << disc_err << "   err_trunc = " << trunc_err
                    << "   estimate = " << err_estimate << "\n";
        
        
            if (true_err > 10. * err_estimate) {
                std::cout << "FAIL: estimate " << err_estimate << " underestimates the true error " << true_err << "\n";
                ok = false;
            }


            if (err_estimate > 10. * true_err) {
                std::cout << "FAIL: estimate " << err_estimate << " overestimates the true error " << true_err << "\n";
                ok = false;
            }
        }

    }

    // 4. AdaptiveIntegrator, same function and exact values as above
    {
        auto fnc = [](double b) { return b * std::exp(-b * b / 2.) / 2.; };

        //toll_rel = 1e-10, toll_abs = 1e-13
        Ogata::AdaptiveIntegrator adaptive;

        const double I1 = adaptive.integrate(fnc, 1.).value;
        const double I2 = adaptive.integrate(fnc, 2.).value;

        std::cout << "Abs Err with AdaptiveIntegrator[y = 1.] = " << std::abs(I1 - 0.3032653298563167) << "\n";
        std::cout << "Abs Err with AdaptiveIntegrator[y = 2.] = " << std::abs(I2 - 0.06766764161830635) << "\n";

        if (std::abs(I1 - 0.3032653298563167) > 1.e-10) {
            std::cout << "FAIL: adaptive integration with y = 1. differs from the exact value by more than 1e-10\n";
            ok = false;
        }

        if (std::abs(I2 - 0.06766764161830635) > 1.e-10) {
            std::cout << "FAIL: adaptive integration with y = 2. differs from the exact value by more than 1e-10\n";
            ok = false;
        }
    }


   return ok ? 0 : 1;
}