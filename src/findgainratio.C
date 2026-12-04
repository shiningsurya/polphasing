#include <iostream>
#include <cmath>

#include <unistd.h>

#include <string>
#include <algorithm>

#include "gaintable.hpp"
#include "ants.hpp"

using real_type = gaintable::real_type;
using complex_type = gaintable::gain_type;

#ifdef TIMING
#include <chrono>
#endif

//#define CHANDEBUG
#include <iomanip>

//#define OFILE
// define this to write debug file


double get_median ( const std::vector<double>& vrr ) {
	// copy
	std::vector<double> rr ( vrr );

	// sort
	std::sort ( rr.begin(), rr.end() );

	// take mid
	const int nn ( rr.size () / 2 );

	return rr [ nn ];
}


#ifdef TIMING
auto start  = std::chrono::high_resolution_clock::now();
auto end    = std::chrono::high_resolution_clock::now();
#endif 

void print_help () {
	std::cout << "findgainratio" << std::endl;
	std::cout << "  Finds the median of medians of gain ratios between gains determined from sources using flux density model and those from sources without any model (assumed unity amplitude)." << std::endl;
	std::cout << "  If :findgainampscaling: returns $gs with gains from sources with known model," << std::endl;
	std::cout << "  we cannot use $gs to write GWB tables of gains from sources with unknown model, " << std::endl;
	std::cout << "  so we find the median of medians of ratio of the two gain amps, " << std::endl;
	std::cout << "  and adjust $gs accordingly so that GWB tables have consistent amps, " << std::endl;
	std::cout << "  median of medians is median (median (over=antennas), over=channels) " << std::endl;
	std::cout << std::endl;
	std::cout << " findgainratio" << std::endl;
	std::cout << "    -h Print help" << std::endl;
	std::cout << "    -s gainampscaling used with know model gain solutions" << std::endl;
	std::cout << "    -k <tag> tag/stem of the complex gains (rr,ll) solved with known model, " << std::endl;
	std::cout << "    -u <tag> tag/stem of the complex gains (rr,ll) solved with unknown model, " << std::endl;
	std::cout << std::endl;
}

int main(int argc, char *argv[]) {
	//std::cout << std::fixed << std::showpos;

	/* hello getopt, my old friend */
	int opt;
	std::string ktag;
	std::string utag;
	float  known_gscale;

	if ( argc < 2 ) {
		print_help ();
		exit (EXIT_SUCCESS);
	}

	while ( (opt = getopt ( argc, argv, "hk:u:s:" )) != -1 ) {
		switch (opt) {
			case 'h':
				print_help ();
				exit (EXIT_SUCCESS);
				break;
			case 's':
				known_gscale  = std::atof (optarg);
				break;
			case 'k':
				ktag  = optarg;
				break;
			case 'u':
				utag  = optarg;
				break;
		} // switch
	} // getopt

	/* other files */
	const std::string path_ktag_rr    = ktag + std::string("_rr.gains");
	const std::string path_ktag_ll    = ktag + std::string("_ll.gains");
	const std::string path_utag_rr    = utag + std::string("_rr.gains");
	const std::string path_utag_ll    = utag + std::string("_ll.gains");

	std::cout << "[inputs]   known_tag="   << ktag  << std::endl;
	std::cout << "[inputs] unknown_tag="   << utag  << std::endl;
	std::cout << "[inputs] known_scale="   << known_gscale << std::endl;

	/***************************************/
	/*      READ GAIN FILE                 */
	/***************************************/
	gaintable::gaintable_t k_rr  = gaintable::read_complex_solutions ( path_ktag_rr );
	gaintable::gaintable_t k_ll  = gaintable::read_complex_solutions ( path_ktag_ll );

	gaintable::gaintable_t u_rr  = gaintable::read_complex_solutions ( path_utag_rr );
	gaintable::gaintable_t u_ll  = gaintable::read_complex_solutions ( path_utag_ll );

	if ( k_rr.size() != u_rr.size() )
		throw std::runtime_error(" number of antennas do not match.");

	if ( k_rr.begin()->second.size() != u_rr.begin()->second.size() )
		throw std::runtime_error(" number of channels do not match.");

	const int nchannels ( k_rr.begin()->second.size() );

	std::vector<gaintable::antname_t> ants;
	ants.reserve ( k_rr.size() );
	for (const auto& pair : k_rr) ants.push_back ( pair.first );


	/***************************************/
	/*        SOLVER RUN                   */
	/***************************************/

	/* main loop */
	std::vector<double>      ratio_rr ( nchannels );
	std::vector<double>      ratio_ll ( nchannels );

	constexpr std::array<char,2> bandmap{'r','l'};

#ifdef OFILE
	std::ofstream of ( ofile );

	of << "chan ant1 ant2 correlation unapplied applied" << std::endl;
	of << std::fixed << std::setprecision(3) << std::showpos;
#endif
	
#ifdef CHANDEBUG
	/* channel 458 has high loss.*/
	for (int ichan = 500; ichan < 501; ichan++) {
#else
//	#pragma omp parallel for num_threads(4) 
	for (int ichan = 0; ichan < nchannels; ichan++) {
#endif

		std::vector<double> antratio_r;
		std::vector<double> antratio_l;

		antratio_r.reserve ( ants.size () );
		antratio_l.reserve ( ants.size () );


		/* iterate over ants of gaintables */
		for (const auto& ant : ants) {

			const auto _kr (std::abs ( k_rr[ant][ichan] ));
			const auto _kl (std::abs ( k_ll[ant][ichan] ));

			const auto _ur (std::abs ( u_rr[ant][ichan] ));
			const auto _ul (std::abs ( u_ll[ant][ichan] ));

			const auto _ratio_r ( _ur / _kr );
			const auto _ratio_l ( _ul / _kl );

			if ( std::isfinite ( _ratio_r ) ) antratio_r.push_back ( _ratio_r );
			if ( std::isfinite ( _ratio_l ) ) antratio_l.push_back ( _ratio_l );

		}

		ratio_rr [ ichan ] = get_median ( antratio_r );
		ratio_ll [ ichan ] = get_median ( antratio_l );

	} // channel
	
	// find median of ratio
	const double scale_rr ( get_median ( ratio_rr ) );
	const double scale_ll ( get_median ( ratio_ll ) );

	std::cout << std::setprecision(2) << " scaling rr:" << scale_rr << " ll:" << scale_ll << std::endl;
	std::cout << " Adjust known gainscaling by rr:" << scale_rr * known_gscale << " ll:" << scale_ll * known_gscale << std::endl;

	return 0;
}



