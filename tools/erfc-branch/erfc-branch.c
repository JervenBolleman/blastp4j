/*
 * The 0.5 <= z < 1.5 branch of ErfImpl in BLAST+ src/algo/blast/core/boost_erf.c, as written and as Boost writes it:
 *
 *     gcc -O2 -o erfc-branch erfc-branch.c -lm && ./erfc-branch
 *
 * The branch declares a seven-coefficient denominator Q and evaluates only Q[0] to Q[5], so Q[6] * (z - 0.5)^6 is
 * dropped. Its four other branches use every coefficient they declare. The dropped term reaches 6.5e-7 of the
 * denominator at the top of the branch, so erfc comes out up to 1e-7 too large there.
 */
#include <math.h>
#include <stdio.h>

/* src/algo/blast/core/boost_erf.c, the z < 1.5 branch, verbatim. */
static const double Y = 0.405935764312744140625;
static const double P[] = {-0.098090592216281240205,
                           0.178114665841120341155,
                           0.191003695796775433986,
                           0.0888900368967884466578,
                           0.0195049001251218801359,
                           0.00180424538297014223957};
static const double Q[] = {1.0,
                           1.84759070983002217845,
                           1.42628004845511324508,
                           0.578052804889902404909,
                           0.12385097467900864233,
                           0.0113385233577001411017,
                           0.337511472483094676155e-5};

static double branch(double z, int with_q6) {
	double x = z - 0.5;
	double p = ((((P[5] * x + P[4]) * x + P[3]) * x + P[2]) * x + P[1]) * x + P[0];
	/* As written: the x^6 term of the denominator is left out. */
	double q = with_q6
			? (((((Q[6] * x + Q[5]) * x + Q[4]) * x + Q[3]) * x + Q[2]) * x + Q[1]) * x + Q[0]
			: ((((Q[5] * x + Q[4]) * x + Q[3]) * x + Q[2]) * x + Q[1]) * x + Q[0];
	return (Y + p / q) * exp(-z * z) / z;
}

int main(void) {
	printf("%8s %22s %13s %13s %12s\n", "z", "erfc(z) (libm)", "as written", "with Q[6]", "dropped/q");
	for (double z = 0.5; z < 1.5001; z += 0.0625) {
		double x = z - 0.5, t = Q[6] * x * x * x * x * x * x;
		double qq = ((((Q[5] * x + Q[4]) * x + Q[3]) * x + Q[2]) * x + Q[1]) * x + Q[0];
		double e = erfc(z);
		printf("%8.4f %22.16e %+13.2e %+13.2e %12.2e\n", z, e, branch(z, 0) / e - 1.0,
				branch(z, 1) / e - 1.0, t / qq);
	}
	return 0;
}
