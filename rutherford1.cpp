#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <iomanip>
#include <string>
#include <vector>
#include <algorithm>

//CONSTANT VALUES (all in SI units)

const double pi = 3.141592653589793;
const double k = 8.98755e9; //Coulomb's constant
const double e = 1.6022e-19;
const double mev_to_j = 1.6022e-13; //1 MeV in Jolues
const int Z_alpha = 2; // atomic number of alpha particle (helium)
const int Z_gold = 79; 

//CONVERTING UNITS

double to_radians(double degrees) {
	return degrees * pi / 180.0;
}

double to_degrees(double radians) {
	return radians * 180.0 / pi;
}

//SCATTERING ANGKE
// b = impact parameter [m] is the perpendicular distance from nucleus to the straight line path the alpha would take if not deflected
// d = distance of closest approach [m], calculated from energy
// scattering angle theta = 2 * arctan(d/2b)

double scattering_angle(double b, double d) {
	if (b < 1e-25) return 180.0; //almost division by 0, directly return 180 w/o doing math
	return to_degrees(2.0 * atan(d / (2.0 * b)));

}

//rutherford scattering formula : dσ/dΩ = (z1*z2*e^2/16*pi*epsilon0*E)^2 / sin^4(theta/2)
// plugging in d=z1*z2*e^2/(4*pi*epsilon0*E), we get dσ/dΩ = (d/4)^2 / sin^4(theta/2)

double cross_section(double theta_degree, double d) {
	double theta = to_radians(theta_degree);
	double s = sin(theta / 2.0);

	if (s < 1e-10) return 0.0; 

	double d4 = d / 4.0;

	return (d4 * d4) / pow(s,4);

}

int main() {

	srand((unsigned int)time(nullptr));
	std::cout << "Rutherford Scattering Simulation\n";
	std::cout << "Alpha particles (He-4) on Gold (Au-197)\n\n";

	//ENERGY

	double kE_MeV = 4.78;
	double kE_J = kE_MeV * mev_to_j;

	//alpha decelerates to 0 at point d from nucleus, all kinetic energy turns into electric potential energy
	// kE=k*z1*z2*e^2/d

	double d = (double)(Z_alpha * Z_gold) * e * e * k / kE_J;


	// printing d in fm (1 fm = 10^-15 m)
	std::cout << std::fixed << std::setprecision(3);
	std::cout << "Alpha energy       : " << kE_MeV << " MeV\n";
	std::cout << "Closest approach d : " << d * 1e15 << " fm\n";
	std::cout << "Gold nucleus radius: ~7 fm\n";
	std::cout << "(the alpha never touches the nucleus)\n\n";

	//TABLE

	std::cout << "Scattering angle for different b:\n";
	std::cout << std::string(40, '-') << "\n";  
	std::cout << std::left                        
		<< std::setw(15) << "b (fm)"
		<< "theta (degrees)\n";
	std::cout << std::string(40, '-') << "\n";

	double b_samples[] = { 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0 };

	for (double b_fm : b_samples) {
		double theta = scattering_angle(b_fm * 1e-15, d);
		std::cout << std::setw(15) << b_fm << theta << "\n";

}

	//MONTE CARLO SIMULATION

	std::cout << "Monte Carlo with 100000 particles\n\n";

	int N = 100000;
	double b_max = 300*1e-15; //we can go further to make the angle even smaller but due to computational cost we'll keep it at 300 (theta=5.7 approx.)
	int bins = 18; //18 bins * 10 degrees 
	int deflected = 0; //counting particles deflected >90 degrees

	std::vector<int> histogram(bins, 0);  // creating a list of 18 bins,all starting at 0
	for (int i = 0; i < N; i++) {
		double r = (double)rand() / RAND_MAX;
		double b = b_max * sqrt(r); //to pick b by area not distance (outer rings are bigger, so they get more hits)
		double theta = scattering_angle(b, d);
		int bin = (int)(theta / 10.0);
		if (bin >= bins) bin = bins - 1; 
		histogram[bin]++;

		if (theta > 90.0) deflected++;
	}

	//printing the histogram
	std::cout << std::left << std::setw(15) << "angle range"
		<< std::setw(8) << "count" << "bar\n";
	std::cout << std::string(55, '-') << "\n";

	int max = *std::max_element(histogram.begin(), histogram.end());

	for (int i = 0; i < bins; i++) {
		std::string label = std::to_string(i * 10) + "-" + std::to_string((i + 1) * 10) + "degrees";

		// scale bar length proportionally to max count
		int bar_length = (max > 0) ? (histogram[i] * 40 / max) : 0;

		std::cout << std::setw(15) << label
			<< std::setw(8) << histogram[i]
			<< std::string(bar_length, '#') << "\n";
	}

	//the historical number
	std::cout << "\nParticles deflected > 90 deg: "
		<< deflected << " / " << N
		<< " (" << std::setprecision(2) << 100.0 * deflected / N << "%)\n\n";

	std::cout << "This small percentage proves the nuclear model.\n";
	std::cout << "Thomson's plum pudding model predicted zero backscattering while Rutherford's nuclear model predicted exactly this.\n\n";


	// SAVING CSV FOR PLOTTING

	std::ofstream csv("rutherford_output.csv");
	csv << "b_fm,theta_degrees,cross_section_m2_per_sr\n";  

	for (double b_fm = 0.1; b_fm <= 200.0; b_fm += 0.5) {

		double b_m = b_fm * 1e-15;   
		double theta = scattering_angle(b_m, d);
		double cs = cross_section(theta, d);

		csv << std::fixed << std::setprecision(4) << b_fm << ","
			<< std::fixed << std::setprecision(4) << theta << ","
			<< std::scientific << std::setprecision(4) << cs << "\n";
	}

	csv.close();
	std::cout << "saved: rutherford_output.csv\n";
	std::cout << "run plot_rutherford.py to visualize\n\n";

	std::cout << "press Enter to exit...\n";
	std::cin.get();

	return 0;   // 0 = program exited successfully
}




