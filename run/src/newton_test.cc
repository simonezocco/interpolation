// Newton's method test for the accuracy

#include <cmath>
#include <cstdio>

int main()
{  
    //zero of J0
    const size_t m = 5;  
    // McMahon with nu = 0
    const double a = (m - 0.25) * M_PI; // McMahon with nu = 0
    double xi = a + 1. / (8. * a) - 31. / (384. * a * a * a)
                + 3779. / (15360. * a * a * a * a * a);


     xi += 1.e-1;

    std::printf(" it     step/xi     xi\n");

    for (int it = 1; it <= 10; it++) {
        // nu = 0 and J_0' = -J_1
        const double step = std::cyl_bessel_j(0., xi) / std::cyl_bessel_j(1., xi);
        xi += step;
        std::printf("%d  %+.2e   %.17g\n", it, step / xi, xi);
    }

    double worst = 0.;
    size_t m_worst = 0;

    for (size_t m = 1; m <= 1000; m++) {

        const double a = (m - 0.25) * M_PI;
        double xi = a + 1. / (8. * a) - 31. / (384. * a * a * a)
                    + 3779. / (15360. * a * a * a * a * a);
        // initialization
        double smallest = 1;
        
        for (int it = 1; it <= 10; it++) {
            const double step = std::cyl_bessel_j(0., xi) / std::cyl_bessel_j(1., xi);
            xi += step;
            smallest = std::fmin(smallest, std::fabs(step) / xi);
        }

        //prendo il più grande dei noise
        if (smallest > worst){
            worst = smallest;
            m_worst = m;
        }
    }

std::printf("largest noise = %.1e at m = %d\n", worst, static_cast<int>(m_worst));

}