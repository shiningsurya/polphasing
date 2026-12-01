/*
 * Crosshand phase gains in `_xp.gains`
 * from noise diode ON - OFF
*/

#include<iostream>

#include <unistd.h>

#include <fstream>
#include <complex>

using complex_type  = std::complex<float>;

#include "lta_file.hpp"
#include "gaintable.hpp"
#include "selftable.hpp"
#include "masktable.hpp"

#ifdef CUSTOM
#include "custom_file.hpp"
#endif

void print_help () {
	std::cout << "xpfromnoise" << std::endl;
	std::cout << "  Measure crosshandphase gains from noise diode ON and OFF" << std::endl;
	std::cout << std::endl;
	std::cout << " xpfromnoise [ARGUMENTS] LTA_FILE" << std::endl;
	std::cout << "    -h Print help" << std::endl;
	std::cout << "    -a <scan> scan number of noise diode ON" << std::endl;
	std::cout << "    -k <scan> scan number of noise diode OFF" << std::endl;
	std::cout << "    -o <ofile> output file to save tables" << std::endl;
	std::cout << "    -T <snr> SNR of magnitude of RL to not flag (default=1)" << std::endl;
	std::cout << "    -l <tag> tag/stem of the full/leakage complex gains, solved using unpolarized scan " << std::endl;
	std::cout << std::endl;
}


int main(int argc, char *argv[]) {

	/* hello getopt, my old friend */
	int opt;
	int on_scan_number;
	int of_scan_number;
	std::string otag;
	std::string leakage_tag;
	std::string lta_path;

	float SNR_THRESHOLD ( 1.0 );

	if ( argc < 2 ) {
		print_help ();
		exit (EXIT_SUCCESS);
	}

	while ( (opt = getopt ( argc, argv, "ha:k:o:T:l:" )) != -1 ) {
		switch (opt) {
			case 'h':
				print_help ();
				exit (EXIT_SUCCESS);
				break;
			case 'l':
				leakage_tag  = optarg;
				break;
			case 'T':
				SNR_THRESHOLD = atof ( optarg );
				break;
			case 'a':
				on_scan_number = atoi ( optarg );
				break;
			case 'k':
				of_scan_number = atoi ( optarg );
				break;
			case 'o':
				otag = optarg;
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

	std::cout << "[inputs] lta=" << lta_path << std::endl;
	std::cout << "[inputs] tag=" << otag << std::endl;
	std::cout << "[inputs] on  scan=" << on_scan_number << std::endl;
	std::cout << "[inputs] off scan=" << of_scan_number << std::endl;
	std::cout << "[inputs] leakage_tag="   << leakage_tag  << std::endl;

	const std::string path_leakage_r  = leakage_tag + std::string("_drl.gains");
	const std::string path_leakage_l  = leakage_tag + std::string("_dlr.gains");

	const std::string save_file_orr  = otag + std::string("_rr.self");
	const std::string save_file_orl  = otag + std::string("_rl.self");
	const std::string save_file_oll  = otag + std::string("_ll.self");
	const std::string save_file_mask = otag + std::string(".mask");
	const std::string save_file_xp   = otag + std::string("_xp.gains");

	/***************************************/
	/*      READ LTA FILE                  */
	/***************************************/
#ifdef CUSTOM
	custom_file lta_file;
#else
	LTA lta_file ( lta_path );
#endif

	int npolarbaselines   = lta_file.nbaselines;
	int nchannels    = lta_file.nchannels;
	float fbw        = lta_file.fbw;
	float fedge      = lta_file.fedge;

	/***************************************/
	/*      READ LEAKAGE FILE              */
	/***************************************/
	gaintable::gaintable_t leakage_r  = gaintable::read_complex_solutions ( path_leakage_r );
	gaintable::gaintable_t leakage_l  = gaintable::read_complex_solutions ( path_leakage_l );

	/***************************************/
	/*      AVERAGE LTA SCAN               */
	/***************************************/
	/* maybe directly read complex<float>  */
  /* NOTICE:avgbldata contains self-terms*/
	LTA::vf_type onbldata ( 2 * npolarbaselines * nchannels, 0.0f );
	LTA::vf_type ofbldata ( 2 * npolarbaselines * nchannels, 0.0f );

	LTA::vf_type sdondata ( 2 * npolarbaselines * nchannels, 0.0f );
	LTA::vf_type sdofdata ( 2 * npolarbaselines * nchannels, 0.0f );

	lta_file.time_average  ( on_scan_number, onbldata, sdondata );
	lta_file.time_average  ( of_scan_number, ofbldata, sdofdata );

	/***************************************/
	/*        SOLVER PREPARE               */
	/***************************************/

	/* Following is for mapping */
	/* (1) Mapping antenna to index  -- ant2idx */

	/**/
	int rant    = 0;
	std::map<LTA::antname_t,int>  ant2idx;
	/* only self_baseline index */
	std::vector<int>     self_baselines;

	/*
	 * This loop only computes ant2idx
	 * and collects self baselines 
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

		/* ID correlation */
		const int pb2corr = band1*2 + band2;

		/* save self baselines */
		if ( ant1 == ant2 && pb2corr == 0 ) self_baselines.push_back ( ib );

	} /* polar baselines */

	const int nantennas   (ant2idx.size()); 

	/***************************************/
	/*      PREPARE TABLES                 */
	/***************************************/
	/* o{rr,ll,rl} are ON-OFF reals */
	selftable::selftable_t    orr      = selftable::prepare_selftables ( nchannels );
	selftable::selftable_t    oll      = selftable::prepare_selftables ( nchannels );
	gaintable::gaintable_t    orl      = gaintable::prepare_gaintables ( nchannels );
	gaintable::gaintable_t    gains_xp = gaintable::prepare_gaintables ( nchannels, gaintable::gain_type(1.0, 0.0) );
	/* need to default 1.0 */

	masktable::masktable_t    tmask    = masktable::prepare_masktables ( nchannels );

	/***************************************/
	/*      MEASURING CROSSHAND PHASES     */
	/***************************************/
	for (int ichan = 0; ichan < nchannels; ichan++) {

		// iterate over self baselines
		for (const int& iself : self_baselines) {

			/* get baseline object */
			const baseline_t&  _bl = lta_file.baselines [ iself ];

			/* get antennas */
			const auto& ant1  = _bl.ant1;
			const auto& ant2  = _bl.ant2;
			if (ant1 != ant2) throw std::runtime_error(" expected self baseline");

			/* index_b1 b2 */
			const auto& iant1 = ant2idx.at(ant1);
			const auto& iant2 = ant2idx.at(ant2);

			/* get leakage */
			const complex_type drl ( leakage_r[ant1][ichan] );
			const complex_type dlr ( leakage_l[ant1][ichan] );

			/* ON-OFF correlations */
			complex_type _rr, _rl, _ll;

			/* get rr */
			{
				/* get baseline object */
				const baseline_t&  _ibl = lta_file.baselines [ iself ];

				/* index in (baseline, channel) complex<float> */
				const int _i     = ichan + nchannels * iself;

				/* get bands */
				const auto& band1 = _ibl.band1;
				const auto& band2 = _ibl.band2;

				/* ID correlation */
				const int pb2corr = band1*2 + band2;
				if ( pb2corr != 0 ) throw std::runtime_error(" data layout inconsistent @ rr");

				const complex_type on ( onbldata[2*_i], onbldata[2*_i + 1] );
				const complex_type of ( ofbldata[2*_i], ofbldata[2*_i + 1] );

				_rr = on - of;

				/* self-correlations rr, ll are real */
				orr[ant1][ichan] = _rr.real ();

			}

			/* get ll */
			{
				/* get baseline object */
				const baseline_t&  _ibl = lta_file.baselines [ iself + 3];

				/* index in (baseline, channel) complex<float> */
				const int _i     = ichan + nchannels * (iself + 3);

				/* get bands */
				const auto& band1 = _ibl.band1;
				const auto& band2 = _ibl.band2;

				/* ID correlation */
				const int pb2corr = band1*2 + band2;
				if ( pb2corr != 3 ) throw std::runtime_error(" data layout inconsistent @ ll");

				const complex_type on ( onbldata[2*_i], onbldata[2*_i + 1] );
				const complex_type of ( ofbldata[2*_i], ofbldata[2*_i + 1] );

				_ll = on - of;

				/* self-correlations rr, ll are real */
				oll[ant1][ichan] = _ll.real ();

			}

			/* get rl */
			{
				/* get baseline object */
				const baseline_t&  _ibl = lta_file.baselines [ iself + 1 ];

				/* index in (baseline, channel) complex<float> */
				const int _i     = ichan + nchannels * (iself+1);

				/* get bands */
				const auto& band1 = _ibl.band1;
				const auto& band2 = _ibl.band2;

				/* ID correlation */
				const int pb2corr = band1*2 + band2;
				if ( pb2corr != 1 ) throw std::runtime_error(" data layout inconsistent @ rl");

				const complex_type on ( onbldata[2*_i], onbldata[2*_i + 1] );
				const complex_type of ( ofbldata[2*_i], ofbldata[2*_i + 1] );

				_rl = on - of;

				/* only leakage correct rl */
				const float _det ( std::norm ( 1.0f - drl*dlr ) );
				complex_type crl = _rl - (drl*_ll) - (std::conj(dlr)*_rr) + (drl*std::conj(dlr)*std::conj(_rl));
				crl /= _det;

				const float std ( 
						sdondata[2*_i]*sdondata[2*_i] + sdondata[2*_i + 1]*sdondata[2*_i + 1] +
						sdofdata[2*_i]*sdofdata[2*_i] + sdofdata[2*_i + 1]*sdofdata[2*_i + 1] 
				);

				const float snr ( std::sqrt ( std::norm ( _rl ) / std ) );

				orl[ant1][ichan]       = crl;
				tmask[ant1][ichan]     = snr / SNR_THRESHOLD;
				gains_xp[ant1][ichan]  = std::polar ( 1.0f, std::arg ( crl ) );

			}

/*
 * tmask is integer mask. 
 * zero of mask means either the data wasn't even seen in the data or
 * its snr was less than the :SNR_THRESHOLD:
 * The integer represents the S/N in integer
*/

		} // self baselines
			
	} // channel
		
	/***************************************/
	/*        WRITE TABLES                 */
	/***************************************/

	gaintable::write_complex_solutions ( gains_xp, save_file_xp );
	gaintable::write_complex_solutions ( orl, save_file_orl );

	selftable::write_selftables ( orr, save_file_orr );
	selftable::write_selftables ( oll, save_file_oll );

	masktable::write_masktables ( tmask, save_file_mask );

	return 0;
}
