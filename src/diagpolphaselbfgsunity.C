#include <iostream>
#include <cmath>

#include <unistd.h>

#include <string>

#include "lta_file.hpp"
#include "gaintable.hpp"
#include "models.hpp"
#include "logsolve.hpp"
#include "ants.hpp"

//#include "LBFGSclean.hpp"
#include "LBFGSdiagonalunity.hpp"

#ifdef CUSTOM
#include "custom_file.hpp"
#endif

#ifdef TIMING
#include <chrono>
#endif

//#define CHANDEBUG

//#define IPRINT

#ifdef TIMING
auto start  = std::chrono::high_resolution_clock::now();
auto end    = std::chrono::high_resolution_clock::now();
#endif 

void print_help () {
	std::cout << "diagpolphaseunity" << std::endl;
	std::cout << "  Solving diagonal Jones matrix for each antenna assuming unity model and using leakages " << std::endl;
	std::cout << std::endl;
	std::cout << " diagpolphase [ARGUMENTS] LTA_FILE" << std::endl;
	std::cout << "    -h Print help" << std::endl;
	std::cout << "    -s <scan> scan number of the LTA file" << std::endl;
	std::cout << "    -l <tag> tag/stem of the full/leakage complex gains, solved using unpolarized scan " << std::endl;
	std::cout << "    -t <tag> tag/stem with which to save log and complex gains" << std::endl;
	std::cout << std::endl;
}

int main(int argc, char *argv[]) {

	/* hello getopt, my old friend */
	int opt;
	int cal_scan_number;
	std::string tag;
	std::string leakage_tag;
	std::string lta_path;

	if ( argc < 2 ) {
		print_help ();
		exit (EXIT_SUCCESS);
	}

	while ( (opt = getopt ( argc, argv, "hs:t:l:" )) != -1 ) {
		switch (opt) {
			case 'h':
				print_help ();
				exit (EXIT_SUCCESS);
				break;
			case 's':
				cal_scan_number = atoi ( optarg );
				break;
			case 't':
				tag  = optarg;
				break;
			case 'l':
				leakage_tag  = optarg;
				break;
		} // switch
	} // getopt
	if ( optind >= argc ) {
		print_help ();
		exit (EXIT_SUCCESS);
	}
	/* lta file*/
	lta_path  = argv[optind];
	optind++;

	/* other files */
	const std::string save_file_gr  = tag + std::string("_rr.gains");
	const std::string save_file_gl  = tag + std::string("_ll.gains");
	const std::string log_file      = tag + std::string(".log");

	const std::string path_leakage_r  = leakage_tag + std::string("_drl.gains");
	const std::string path_leakage_l  = leakage_tag + std::string("_dlr.gains");


	std::cout << "[inputs] lta="   << lta_path << std::endl;
	std::cout << "[inputs] tag="   << tag  << std::endl;
	std::cout << "[inputs] scan="  << cal_scan_number << std::endl;
	std::cout << "[inputs] leakage_tag="   << leakage_tag  << std::endl;

	/***************************************/
	/*      READ LEAKAGE FILE              */
	/***************************************/
	gaintable::gaintable_t leakage_r  = gaintable::read_complex_solutions ( path_leakage_r );
	gaintable::gaintable_t leakage_l  = gaintable::read_complex_solutions ( path_leakage_l );

	/***************************************/
	/*      READ LTA FILE                  */
	/***************************************/
#ifdef CUSTOM
	std::cout << "[customfile] This code is modified to run with customfile input." << std::endl;
	std::cout << "[customfile] Given LTA file is not read." << std::endl;
	custom_file lta_file;
#else
	LTA lta_file ( lta_path );
#endif

	int npolarbaselines   = lta_file.nbaselines;
	int nbaselines   = npolarbaselines/4;
	int nchannels    = lta_file.nchannels;
	float fbw        = lta_file.fbw;
	float fedge      = lta_file.fedge;

	/***************************************/
	/*      AVERAGE LTA SCAN               */
	/***************************************/
	/* maybe directly read complex<float>  */
  /* NOTICE:avgbldata contains self-terms*/
	LTA::vf_type avgbldata ( 2 * npolarbaselines * nchannels, 0. );

	const LTA::scan_t cal_scan = lta_file.get_scan ( cal_scan_number );

	lta_file.time_average  ( cal_scan_number, avgbldata );

	/***************************************/
	/*        UVCUT  PREPARE               */
	/***************************************/

	//const ants::baseline_uv buv = ants::calculate_uvwave ( cal_scan.mjd, cal_scan.ra, cal_scan.dec, calmodel.fedge );

	/***************************************/
	/*        SOLVER PREPARE               */
	/***************************************/

	/* Following is for mapping */
	/* (1) Mapping antenna to index  -- ant2idx */

	/**/
	int rant    = 0;
	std::map<LTA::antname_t,int>  ant2idx;
	/* contains noself_baseline index */
	std::vector<int>     noself_baselines;

	/*
	 * This loop only computes ant2idx
	 * and collects noself baselines 
	 */
	for (int ib = 0; ib < npolarbaselines; ib++) {

		/* get baseline object */
		const baseline_t&  _bl = lta_file.baselines [ ib ];

		/* building ant2idx */
		const auto& ant1  = _bl.ant1;
		const auto& band1 = _bl.band1;
		if ( ant2idx.find ( ant1 ) == ant2idx.end() ) {
			ant2idx.emplace ( ant1, rant );
			rant++;
		}
		const auto& ant2  = _bl.ant2;
		const auto& band2 = _bl.band2;
		if ( ant2idx.find ( ant2 ) == ant2idx.end() ) {
			ant2idx.emplace ( ant2, rant );
			rant++;
		}

		/* we want noself baselines */
		if ( ant1 != ant2 ) noself_baselines.push_back ( ib );

	} /* polar baselines */

	/***************************************/
	/*        MEASURE PAR ANGLES           */ 
	/***************************************/

	/*
	 *  We put the par angles in map ant2par. 
	 *  <antname_t,real_type>
	*/

	const ants::ant2par_t antpar = ants::calculate_parallactic_angle ( cal_scan.mjd, cal_scan.ra, cal_scan.dec );

	/***************************************/
	/*        SOLVER RUN                   */
	/***************************************/
	/*
	 * Need to ignore self-terms
	 *
	 * given nantennas, 
	 * nbaselines will be 0.5*nantennas*(nantennas+1)*4
	 *
	 * noself_nbaselines will be 0.5*nantennas*(nantennas-1)*4
	 *
	 * ndata = 2 * noself_nbaselines
	 * npar  = 4 * nantennas
	 *
	 */
	int nantennas    = ant2idx.size(); 
	int n_noself_baselines  = noself_baselines.size();
	if ( n_noself_baselines != (0.5 * nantennas * ( nantennas - 1 ) * 4) ) {
		throw std::runtime_error ("baseline count mismatch");
	}

	/* logging */
	logging::log_t   logger ( nchannels );

	/* gain tables */
	gaintable::gaintable_t    solved_gains_gr = gaintable::prepare_gaintables ( nchannels );
	gaintable::gaintable_t    solved_gains_gl = gaintable::prepare_gaintables ( nchannels );

	/* main loop */
	std::cout << " Starting main solving loop" << std::endl;

	auto total_start = std::chrono::high_resolution_clock::now();
	
#ifdef CHANDEBUG
	/* channel 458 has high loss.*/
	for (int ichan = 500; ichan < 501; ichan++) {
#else
	//#pragma omp parallel for num_threads(4) 
	for (int ichan = 0; ichan < nchannels; ichan++) {
#endif
		/* when parallelizing inside loop */
		/* this will be doing a lot of mallocs */

		/* data package */
		LBFGS::uata_t  pkg ( 
				n_noself_baselines, 
				nantennas
		);

		/* initialize data */
		for ( int ii = 0; ii < n_noself_baselines; ii++ ) {

			/* ensures this is index of noself baseline */
			/* which is consistent with lta_file        */
			/* ipb only for reading */
			const int ipb    = noself_baselines[ii];

			/* actual baseline */
			const int ib  ( ii / 4 );

			/* mod , must be pb2corr */
			const int im ( ii - (4*ib) );

			/* index in (baseline, channel) complex<float> */
			const int _i     = ichan + nchannels * ipb;

			/* get baseline object */
			const baseline_t&  _bl = lta_file.baselines [ ipb ];

			/*
			 * (0,0) = rr -> 0 
			 * (0,1) = rl -> 1 
			 * (1,0) = lr -> 2 
			 * (1,1) = ll -> 3
			 */

			/* get antennas */
			const auto& ant1  = _bl.ant1;
			const auto& ant2  = _bl.ant2;

			/* get bands */
			const auto& band1 = _bl.band1;
			const auto& band2 = _bl.band2;


			/* ID correlation */
			const int pb2corr = band1*2 + band2;
			if (pb2corr != im) throw std::runtime_error(" corr geometry not expected ");

			/* index_b1 b2 */
			const auto& iant1 = ant2idx.at(ant1);
			const auto& iant2 = ant2idx.at(ant2);

			/* copy data */
			const float _real ( avgbldata[2*_i] );
			const float _imag ( avgbldata[2*_i + 1] );

			// correlation index
			pkg.pb2corr  [ ii ] = pb2corr;

			// data
			pkg.data [ ii ]   = LBFGS::complex_type (  _real,  _imag );

			// antenna indices
			pkg.iant1 [ ib ]    = iant1;
			pkg.iant2 [ ib ]    = iant2;

		} /* baselines */

		/* initialize zpar and leakages */
		for (auto _i = ant2idx.begin(); _i != ant2idx.end(); ++_i) {

			const auto& iant = _i->first;
			const auto& idx  = _i->second;

			// load leakages
			pkg.lgains [2*idx]      = leakage_r[iant][ichan];
			pkg.lgains [2*idx + 1]  = leakage_l[iant][ichan];

			// load zpar
			pkg.zpar[idx]    = std::polar ( 1.0f, antpar.at(iant) );
		} /* antennas */

		/* perform solving */
#ifdef TIMING
		start  = std::chrono::high_resolution_clock::now();
#endif

		LBFGS::DiagonalUnpolarizedSolver    solver (nantennas);
		auto cost  = solver.solve ( pkg );

#ifdef TIMING
		end   = std::chrono::high_resolution_clock::now();
		std::chrono::duration<double,std::milli> duration = end - start;
		logger.time   [ ichan ]  += duration.count();
#endif

		logger.sse    [ ichan ]  = cost;
		//logger.sse_rr [ ichan ]  = cost[0];
		//logger.sse_ll [ ichan ]  = cost[3];
		logger.nfev   [ ichan ]  = solver.niter;
		logger.info   [ ichan ]  = solver.rcode;
		logger.gnorm  [ ichan ]  = solver.gnorm;

		/* save into gain table */
		/* gainnormalizer 
		 * with first antenna gains
		*/
		const auto norm_ref_gr ( conj ( pkg.cgains[0] ) / std::abs ( pkg.cgains[0] ) );
		const auto norm_ref_gl ( conj ( pkg.cgains[1] ) / std::abs ( pkg.cgains[1] ) );
		for (auto _i = ant2idx.begin(); _i != ant2idx.end(); ++_i) {

			const auto& iant = _i->first;
			const auto& idx  = _i->second;

			const LBFGS::complex_type rr ( pkg.cgains[2*idx + 0] );
			const LBFGS::complex_type ll ( pkg.cgains[2*idx + 1] );

			solved_gains_gr[iant][ichan]  = rr * norm_ref_gr;
			solved_gains_gl[iant][ichan]  = ll * norm_ref_gl;

		} /* ant2idx */

	} // channel

	/***************************************/
	/*        WRITE GAINTABLES             */
	/***************************************/
	gaintable::write_complex_solutions ( solved_gains_gr, save_file_gr );
	gaintable::write_complex_solutions ( solved_gains_gl, save_file_gl );

	/***************************************/
	/*        WRITE LOG                    */
	/***************************************/
	logging::write_log ( logger, log_file );

	auto total_end = std::chrono::high_resolution_clock::now();
	std::chrono::duration<float> total_duration = total_end - total_start;

	std::cout << std::setprecision(3) << std::endl << " Total solving took " << total_duration.count() << " seconds ..." << std::endl;

	return 0;
}



