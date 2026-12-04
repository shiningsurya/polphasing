#pragma once

#include "lbfgs.h"

#include <complex>
#include <array>
#include <vector>

namespace LBFGS {

	/* data package */
	using real_type    = lbfgsfloatval_t; 
	using complex_type = std::complex<real_type>; 
	using vi_type      = std::vector<int>;
	using vr_type      = std::vector<real_type>;
	using vc_type      = std::vector<complex_type>;

	struct unity_data_t {
		/*
		* This fitting is done per channel. 
		*/

		/*
		* These are brightness matrix elements.
		* That come from the model.
		*/
		const int                npolarbaselines;
		const int                nbaselines;
		const int                nantennas;

		/*
		* Indices of antenna1 and antenna2.
		* size of nbaselines
		*/
		vi_type                  iant1;
		vi_type                  iant2;
 
		/*
		 * correlation type.
		 * rr:0, rl:1, lr:2, ll:3
		 * size of npolarbaselines
		 * XXX we do not need this
		*/
		vi_type                  pb2corr;

		/*
		* Complex data
		* size of npolarbaselines
		*/
		vc_type                  data;

		/*
		 * diagonal gains
		 * size=2*nantennas
		 *
		 * leakage gains
		 * size=2*nantennas
		*/
		vc_type                  cgains;
		vc_type                  lgains;

		/*
		* These are parallactic jones elements
		* in complex exponential
		* size of nantennas
		*/
		vc_type                  zpar;


		/* state */
		real_type                cost;
		real_type                gnorm;
		int                      niter;

		unity_data_t ( 
				int npbl, int nant
				) : npolarbaselines(npbl), nbaselines(npbl/4), nantennas(nant), 
			iant1(nbaselines), iant2(nbaselines), pb2corr(npolarbaselines), data(npolarbaselines),
			cgains (2*nantennas, complex_type(1.0f, 0.0f)),
			lgains (2*nantennas, complex_type(0.0f, 0.0f)),
			zpar(nantennas),
		 cost (0.0f), gnorm(0.0f), niter(0) {}
	}; 

	using uata_t     = struct unity_data_t;

	/*
	 * Objective functions
	 * compute cost and gradient in one pass.
	 * instance is a pointer to data_t
	 *
	*/
	lbfgsfloatval_t unpolarized (void *instance, const lbfgsfloatval_t *x, lbfgsfloatval_t *g, const int n, const lbfgsfloatval_t step);

	int progress_reporter (void *instance, const lbfgsfloatval_t *x, const lbfgsfloatval_t *g, const lbfgsfloatval_t fx, const lbfgsfloatval_t xnorm, const lbfgsfloatval_t gnorm, const lbfgsfloatval_t step, int n, int k, int ls );

	/*
	 * Solver interfaces
	*/
	struct DiagonalUnpolarizedSolver {
		/*
		 * Solves Srr and Sll jointly
		*/
		/* number of variables/parameters */
		const int             nantennas;
		const int             n; 

		/* all parameters of the solver */
		lbfgs_parameter_t    param;

		/* xpar, grad */
		lbfgsfloatval_t      *xpar;
		lbfgsfloatval_t       cost;
		lbfgsfloatval_t      gnorm;
		lbfgsfloatval_t      rcode;
		int                  niter;

		// ctor
		DiagonalUnpolarizedSolver (int _nant, int n_hessian_corrections = 24, int max_iterations = 1000) : 
			nantennas(_nant), 
			n ( nantennas*4 ), 
			niter(0) 
		{
			/* load default first*/
			lbfgs_parameter_init(&param);

			/* number of corrections to the hessian matrix */
			param.m                 = n_hessian_corrections;
			/* max iterations */
			param.max_iterations    = max_iterations;
			/* max linesearch */
			param.max_linesearch    = 24;

			xpar   = lbfgs_malloc ( n );

			/* initialize xpar */
			std::fill ( xpar, xpar + n, 0.0f ); 
		}

		void loadgains ( const uata_t &pkg ) {
			/*
			 * Load unity_data_t::cgains into respective xpars
			*/

			for (int iant = 0; iant < nantennas; iant++) {

				const complex_type _grr ( pkg.cgains[2*iant + 0] );
				const complex_type _gll ( pkg.cgains[2*iant + 1] );

				xpar[4*iant + 0] = _grr.real();
				xpar[4*iant + 1] = _grr.imag();
				xpar[4*iant + 2] = _gll.real();
				xpar[4*iant + 3] = _gll.imag();
			}
		}

		void savegains ( uata_t &pkg ) {
			/*
			 * Save xpar_rr, xpar_ll into unity_data_t::cgains
			*/

			for (int iant = 0; iant < nantennas; iant++) {

				const complex_type _grr ( xpar[4*iant + 0], xpar[4*iant + 1] );
				const complex_type _gll ( xpar[4*iant + 2], xpar[4*iant + 3] );

				pkg.cgains[2*iant + 0] = _grr;
				pkg.cgains[2*iant + 1] = _gll;
			}
		}

		// dtor
		~DiagonalUnpolarizedSolver() {
			if (xpar) lbfgs_free ( xpar );
		}

		/* solving methods */
		real_type solve (uata_t& pkg);

	}; // solver
	 
}; // namespace

