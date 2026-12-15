#include "BaseBinaryStar.h"
#include "CircumbinaryDisk.h"
#include <fenv.h>
#include <algorithm>

#include "vector3d.h"


// gsl includes
#include <gsl/gsl_poly.h>

// CBD reservoir bookkeeping tolerances used only by BaseBinaryStar.
namespace {
constexpr double CBD_RESERVOIR_COMPLETION_ABSOLUTE_TOLERANCE_MSOL = 1.0E-12;
constexpr double CBD_RESERVOIR_COMPLETION_RELATIVE_TOLERANCE      = 1.0E-10;
}

/* Constructor
 *
 * Parameter p_Seed is the seed for the random number generator - see main.cpp for an
 * explanation of how p_Seed is derived.
 * 
 * Parameter p_Id is the id of the binary - effectively an index - which is added as
 * a suffix to the filenames of any detailed output files created.
 */


// binary is generated according to distributions specified in program options
BaseBinaryStar::BaseBinaryStar(const unsigned long int p_Seed, const long int p_Id) {

    ERROR error = ERROR::NONE;

    SetInitialValues(p_Seed, p_Id);                                                                                                     // start construction of the binary
                        
    // generate initial properties of binary
    // check that the constituent stars are not touching
    // also check m2 > m2min

    bool done = false;
    bool rlof = false;

    // determine if any if the initial conditions are sampled
    // we consider eccentricity distribution = ECCENTRICITY_DISTRIBUTION::ZERO to be not sampled!
    // we consider metallicity distribution = METALLICITY_DISTRIBUTION::ZSOLAR to be not sampled!
    bool sampled = OPTIONS->OptionDefaulted("initial-mass-1")  ||
                   OPTIONS->OptionDefaulted("initial-mass-2")  ||
                  (OPTIONS->OptionDefaulted("metallicity")     && OPTIONS->MetallicityDistribution() != METALLICITY_DISTRIBUTION::ZSOLAR) ||
                  (OPTIONS->OptionDefaulted("semi-major-axis") && OPTIONS->OptionDefaulted("orbital-period"))                             ||
                  (OPTIONS->OptionDefaulted("eccentricity")    && OPTIONS->EccentricityDistribution() != ECCENTRICITY_DISTRIBUTION::ZERO);


    // Single stars are provided with a kick structure that specifies the values of the random
    // number to be used to generate to kick magnitude, and the actual kick magnitude specified
    // by the user via program option --kick-magnitude 
    //
    // See typedefs.h for the kick structure.
    //
    // We can't just pick up the values of the options inside Basestar.cpp because the constituents
    // of binaries get different values, so use different options. The Basestar.cpp code doesn't 
    // know if the star is a single star (SSE) or a constituent of a binary (BSE) - it only knows 
    // that it is a star - so we have to setup the kick structures here for each constituent star.

    KickParameters kickParameters1;
    kickParameters1.magnitudeRandomSpecified = !OPTIONS->OptionDefaulted("kick-magnitude-random-1");
    kickParameters1.magnitudeRandom          = OPTIONS->KickMagnitudeRandom1();
    kickParameters1.magnitudeSpecified       = !OPTIONS->OptionDefaulted("kick-magnitude-1");
    kickParameters1.magnitude                = OPTIONS->KickMagnitude1();
    kickParameters1.phiSpecified             = !OPTIONS->OptionDefaulted("kick-phi-1");
    kickParameters1.phi                      = OPTIONS->SN_Phi1();
    kickParameters1.thetaSpecified           = !OPTIONS->OptionDefaulted("kick-theta-1");
    kickParameters1.theta                    = OPTIONS->SN_Theta1();
    kickParameters1.meanAnomalySpecified     = !OPTIONS->OptionDefaulted("kick-mean-anomaly-1");
    kickParameters1.meanAnomaly              = OPTIONS->SN_MeanAnomaly1();

    KickParameters kickParameters2;
    kickParameters2.magnitudeRandomSpecified = !OPTIONS->OptionDefaulted("kick-magnitude-random-2");
    kickParameters2.magnitudeRandom          = OPTIONS->KickMagnitudeRandom2();
    kickParameters2.magnitudeSpecified       = !OPTIONS->OptionDefaulted("kick-magnitude-2");
    kickParameters2.magnitude                = OPTIONS->KickMagnitude2();
    kickParameters2.phiSpecified             = !OPTIONS->OptionDefaulted("kick-phi-2");
    kickParameters2.phi                      = OPTIONS->SN_Phi2();
    kickParameters2.thetaSpecified           = !OPTIONS->OptionDefaulted("kick-theta-2");
    kickParameters2.theta                    = OPTIONS->SN_Theta2();
    kickParameters2.meanAnomalySpecified     = !OPTIONS->OptionDefaulted("kick-mean-anomaly-2");
    kickParameters2.meanAnomaly              = OPTIONS->SN_MeanAnomaly2();

    // loop here to find initial conditions that suit our needs
    // if the user supplied all initial conditions, no loop
    // loop for a maximum of MAX_BSE_INITIAL_CONDITIONS_ITERATIONS - it hasn't (that I
    // know of) been a problem in the past, but we should have a guard on the loop so
    // that we don't loop forever - probably more important now that the user can specify
    // initial conditions (so might leave the insufficient space for the  (say) one to be
    // sampled...)

    int tries = 0;
    do {

        double mass1 = !OPTIONS->OptionDefaulted("initial-mass-1")                                                                      // user specified primary mass?
                        ? OPTIONS->InitialMass1()                                                                                       // yes, use it
                        : utils::SampleInitialMass(OPTIONS->InitialMassFunction(),                                                      // no - sample it 
                                                   OPTIONS->InitialMassFunctionMax(), 
                                                   OPTIONS->InitialMassFunctionMin(), 
                                                   OPTIONS->InitialMassFunctionPower());

        double mass2 = 0.0;                      
        if (!OPTIONS->OptionDefaulted("initial-mass-2")) {                                                                              // user specified secondary mass?
            mass2 = OPTIONS->InitialMass2();                                                                                            // yes, use it
        }
        else {                                                                                                                          // no - sample it
            // first, determine mass ratio q    
            double q = !OPTIONS->OptionDefaulted("mass-ratio")                                                                          // user specified mass ratio?
                        ? OPTIONS->MassRatio()                                                                                          // yes, use it
                        : utils::SampleMassRatio(OPTIONS->MassRatioDistribution(),                                                      // no - sample it
                                                 OPTIONS->MassRatioDistributionMax(), 
                                                 OPTIONS->MassRatioDistributionMin());

            mass2 = mass1 * q;                                                                                                          // calculate mass2 using mass ratio                                                                     
        }

        double metallicity = !OPTIONS->OptionDefaulted("metallicity")                                                                   // user specified metallicity?
                                ? OPTIONS->Metallicity()                                                                                // yes, use it
                                : utils::SampleMetallicity(OPTIONS->MetallicityDistribution(),                                          // no, sample it
                                                           OPTIONS->MetallicityDistributionMax(), 
                                                           OPTIONS->MetallicityDistributionMin());

        if (!OPTIONS->OptionDefaulted("semi-major-axis")) {                                                                             // user specified semi-major axis?
            m_SemiMajorAxis = OPTIONS->SemiMajorAxis();                                                                                 // yes, use it
        }
        else {                                                                                                                          // no, semi-major axis not specified
            if (!OPTIONS->OptionDefaulted("orbital-period")) {                                                                          // user specified orbital period?
                m_SemiMajorAxis = utils::ConvertPeriodInDaysToSemiMajorAxisInAU(mass1, mass2, OPTIONS->OrbitalPeriod());                // yes - calculate semi-major axis from period
            }
            else {                                                                                                                      // no
                if (!OPTIONS->OptionDefaulted("semi-major-axis-distribution") ||                                                        // user specified semi-major axis distribution, or
                     OPTIONS->OptionDefaulted("orbital-period-distribution" )) {                                                        // user did not specify oprbital period distribution
                    ERROR error;
                    std::tie(error, m_SemiMajorAxis) = utils::SampleSemiMajorAxis(OPTIONS->SemiMajorAxisDistribution(),                 // yes, sample from semi-major axis distribution (might be default), assumes Opik's law (-1.0 exponent)
                                                                                  OPTIONS->SemiMajorAxisDistributionMax(), 
                                                                                  OPTIONS->SemiMajorAxisDistributionMin(),
                                                                                  OPIKS_LAW_SEMIMAJOR_AXIS_DISTRIBUTION_POWER,
                                                                                  OPTIONS->OrbitalPeriodDistributionMax(), 
                                                                                  OPTIONS->OrbitalPeriodDistributionMin(), 
                                                                                  mass1, 
                                                                                  mass2);
                    THROW_ERROR_IF(error == ERROR::UNKNOWN_SEMI_MAJOR_AXIS_DISTRIBUTION, error, "Sampling semi-major axis");            // throw error if necessary
                    SHOW_WARN_IF(error == ERROR::NO_CONVERGENCE, error, "Sampling semi-major axis");                                    // show warning if necessary
                }
                else {                                                                                                                  // no - sample from orbital period distribution
                    double orbitalPeriod = utils::SampleOrbitalPeriod(OPTIONS->OrbitalPeriodDistribution(),                              
                                                                      OPTIONS->OrbitalPeriodDistributionMax(), 
                                                                      OPTIONS->OrbitalPeriodDistributionMin());

                    m_SemiMajorAxis = utils::ConvertPeriodInDaysToSemiMajorAxisInAU(mass1, mass2, orbitalPeriod);                       // calculate semi-major axis from period
                }
            }
        }

        m_Eccentricity = !OPTIONS->OptionDefaulted("eccentricity")                                                                      // user specified eccentricity?
                            ? OPTIONS->Eccentricity()                                                                                   // yes, use it
                            : utils::SampleEccentricity(OPTIONS->EccentricityDistribution(),                                            // no, sample it
                                                        OPTIONS->EccentricityDistributionMax(), 
                                                        OPTIONS->EccentricityDistributionMin());

        // binary star contains two instances of star to hold masses, radii and luminosities.
        // star 1 initially more massive
        m_Star1 = !OPTIONS->OptionDefaulted("rotational-frequency-1")                                                                   // user specified primary rotational frequency?
                    ? new BinaryConstituentStar(m_RandomSeed, mass1, metallicity, kickParameters1, OPTIONS->RotationalFrequency1() * SECONDS_IN_YEAR) // yes - use it (convert from Hz to cycles per year - see BaseStar::CalculateZAMSAngularFrequency())
                    : new BinaryConstituentStar(m_RandomSeed, mass1, metallicity, kickParameters1);                                     // no - let it be calculated

        m_Star2 = !OPTIONS->OptionDefaulted("rotational-frequency-2")                                                                   // user specified secondary rotational frequency?
                    ? new BinaryConstituentStar(m_RandomSeed, mass2, metallicity, kickParameters2, OPTIONS->RotationalFrequency2() * SECONDS_IN_YEAR) // yes - use it (convert from Hz to cycles per year - see BaseStar::CalculateZAMSAngularFrequency())
                    : new BinaryConstituentStar(m_RandomSeed, mass2, metallicity, kickParameters2);                                     // no - let it be calculated

        double starToRocheLobeRadiusRatio1 = (m_Star1->Radius() * RSOL_TO_AU) / (m_SemiMajorAxis * (1.0 - m_Eccentricity) * CalculateRocheLobeRadius_Static(mass1, mass2));
        double starToRocheLobeRadiusRatio2 = (m_Star2->Radius() * RSOL_TO_AU) / (m_SemiMajorAxis * (1.0 - m_Eccentricity) * CalculateRocheLobeRadius_Static(mass2, mass1));

        m_Flags.massesEquilibrated         = false;                                                                                     // default
        m_Flags.massesEquilibratedAtBirth  = false;                                                                                     // default

        rlof = utils::Compare(starToRocheLobeRadiusRatio1, 1.0) > 0 || utils::Compare(starToRocheLobeRadiusRatio2, 1.0) > 0;            // either star overflowing Roche Lobe?

        if (rlof && OPTIONS->AllowRLOFAtBirth()) {                                                                                      // over-contact binaries at birth allowed?    
            m_Flags.massesEquilibratedAtBirth = true;                                                                                   // record that we've equilbrated at birth

            mass1            = (mass1 + mass2) / 2.0;                                                                                   // equilibrate masses
            mass2            = mass1;                                                                                                   // ditto
            
            double M         = mass1 + mass2;
            double m1m2      = mass1 * mass2;
            m_SemiMajorAxis *= 16.0 * m1m2 * m1m2 / (M * M * M * M) * (1.0 - (m_Eccentricity * m_Eccentricity));                        // circularise; conserve angular momentum

            m_Eccentricity   = 0.0;                                                                                                     // now circular

            // create new stars with equal masses - all other ZAMS values recalculated
            delete m_Star1;
            m_Star1 = !OPTIONS->OptionDefaulted("rotational-frequency-1")                                                               // user specified primary rotational frequency?
                        ? new BinaryConstituentStar(m_RandomSeed, mass1, metallicity, kickParameters1, OPTIONS->RotationalFrequency1() * SECONDS_IN_YEAR) // yes - use it (convert from Hz to cycles per year - see BaseStar::CalculateZAMSAngularFrequency())
                        : new BinaryConstituentStar(m_RandomSeed, mass1, metallicity, kickParameters1);                                 // no - let it be calculated

            delete m_Star2;
            m_Star2 = !OPTIONS->OptionDefaulted("rotational-frequency-2")                                                               // user specified secondary rotational frequency?
                        ? new BinaryConstituentStar(m_RandomSeed, mass2, metallicity, kickParameters2, OPTIONS->RotationalFrequency2() * SECONDS_IN_YEAR) // yes - use it (convert from Hz to cycles per year - see BaseStar::CalculateZAMSAngularFrequency())
                        : new BinaryConstituentStar(m_RandomSeed, mass2, metallicity, kickParameters2);                                 // no - let it be calculated
        
            starToRocheLobeRadiusRatio1 = (m_Star1->Radius() * RSOL_TO_AU) / (m_SemiMajorAxis * CalculateRocheLobeRadius_Static(mass1, mass2)); //eccentricity already zero
            starToRocheLobeRadiusRatio2 = (m_Star2->Radius() * RSOL_TO_AU) / (m_SemiMajorAxis * CalculateRocheLobeRadius_Static(mass2, mass1));
        }

        m_Star1->SetCompanion(m_Star2);
        m_Star2->SetCompanion(m_Star1);

        // check whether our initial conditions are good
        // if they are - evolve the binary
        // if they are not ok:
        //    - if we sampled at least one of them, sample again
        //    - if all were user supplied, set error - Evolve() will show the error and return without evolving

        bool ok = !((!OPTIONS->AllowRLOFAtBirth() && rlof) ||                                                                           // rolf?
                    (!OPTIONS->AllowTouchingAtBirth() && (m_SemiMajorAxis * AU_TO_RSOL) < (m_Star1->Radius() + m_Star2->Radius())) ||   // merger?
                    (utils::Compare(mass2, MINIMUM_INITIAL_MASS) < 0));                                                                 // M2 < minimum?

        done = ok;
        if (!sampled && !ok) {
            error = ERROR::INVALID_INITIAL_ATTRIBUTES;
            done  = true;
        }

    } while (!done && ++tries < MAX_BSE_INITIAL_CONDITIONS_ITERATIONS);

    if (!done) error = ERROR::INVALID_INITIAL_ATTRIBUTES;                                                                               // too many iterations - bad initial conditions

    if (error != ERROR::NONE) {                                                                                                         // ok?
        m_EvolutionStatus   = EVOLUTION_STATUS::BINARY_ERROR;                                                                           // set evolutionary status
        (void)PrintSystemParameters();                                                                                                  // no - print (log) binary system parameters
        THROW_ERROR(error);                                                                                                             // throw error - can't return it...
    }
    else {                                                                                                                              // yes - ok
        SetRemainingValues();                                                                                                           // complete the construction of the binary
    }
}


/*
 * Initiate the construction of the binary - initial values
 *
 *
 * void SetInitialValues(const long int p_Id)
 *
 * @param   [IN]    p_Id                        Ordinal value of binary - see constructor notes above
 */
void BaseBinaryStar::SetInitialValues(const unsigned long int p_Seed, const long int p_Id) {

    m_Error             = ERROR::NONE;                                                                                                  // we can safely set this here

    m_ObjectId          = globalObjectId++;
    m_ObjectPersistence = OBJECT_PERSISTENCE::PERMANENT;
    m_RandomSeed        = p_Seed;
    m_Id                = p_Id;

    m_EvolutionStatus   = EVOLUTION_STATUS::CONTINUE;

    if (OPTIONS->PopulationDataPrinting()) {                                                                                            // user wants to see details of binary?
        SAY("Using supplied random seed " << m_RandomSeed << " for Binary Star id = " << m_ObjectId);                                   // yes - show them
    }
}


/*
 * Complete the construction of the binary - remaining values
 *
 *
 * void SetRemainingValues()
 */
void BaseBinaryStar::SetRemainingValues() {

    // Initialise other parameters
    m_SemiMajorAxisPrev           = m_SemiMajorAxis;
    m_EccentricityPrev            = m_Eccentricity;
    m_SemiMajorAxisPreRLOF        = m_SemiMajorAxis;
    m_EccentricityPreRLOF         = m_Eccentricity;

    // initial binary parameters - kept constant as a record of the initial parameters of the binary
    m_SemiMajorAxisInitial        = m_SemiMajorAxis;
    m_EccentricityInitial         = m_Eccentricity;

    // initialise variables to hold parameters prior to supernova explosion
    m_SemiMajorAxisPreSN          = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_EccentricityPreSN           = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_OrbitalVelocityPreSN        = DEFAULT_INITIAL_DOUBLE_VALUE;

    // initialise variables to hold parameters at DCO formation
    m_SemiMajorAxisAtDCOFormation = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_EccentricityAtDCOFormation  = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_RestartTimestepAfterImmediateEvent           = false;

    double momentOfInertia1       = m_Star1->CalculateMomentOfInertiaAU();
    double momentOfInertia2       = m_Star2->CalculateMomentOfInertiaAU();

    m_TotalEnergy                 = CalculateTotalEnergy(m_SemiMajorAxis, m_Star1->Mass(), m_Star2->Mass(), m_Star1->Omega(), m_Star2->Omega(), momentOfInertia1, momentOfInertia2);

    m_TotalAngularMomentum        = CalculateAngularMomentum(m_SemiMajorAxis, m_Eccentricity, m_Star1->Mass(), m_Star2->Mass(), m_Star1->Omega(), m_Star2->Omega(), momentOfInertia1, momentOfInertia2);
    m_TotalAngularMomentumPreRLOF = m_TotalAngularMomentum;
    m_TotalAngularMomentumPrev    = m_TotalAngularMomentum;
    
    if (OPTIONS->CHEMode() != CHE_MODE::NONE) {                                                                                                         // CHE enabled?

        // CHE enabled; we will assume that the rotational frequency equals the orbital frequency to check for CHE, and, if so, set the frequency to that frequency [generally, any realistic tides on the not-evolved pre MS track should be sufficient to yield a tidally locked binary in this case]

        double omega = OrbitalAngularVelocity();                                                                                                        // orbital angular velocity

        // check for CHE
        //
        // here we need to change from MS_* -> CH, or from CH->MS* based on the binary orbital frequency, assuming that the stars are tidally locked
        // set the spin to the orbital frequency, unless the user has specified a spin frequency

        // star 1
        if (utils::Compare(omega, m_Star1->OmegaCHE()) >= 0) {                                                                                          // star 1 CH?
            if (m_Star1->StellarType() != STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS) {
                (void)m_Star1->SwitchTo(STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS, true);                                                                    // yes, switch if not already Chemically Homogeneous
                if (OPTIONS->OptionDefaulted("rotational-frequency-1")) m_Star1->SetOmega(omega); }                                                     // set spin to orbital frequency unless user specified
        }
        else if (m_Star1->MZAMS() <= 0.7) {                                                                                                             // no - MS - initial mass determines actual type  (don't use utils::Compare() here)
            if (m_Star1->StellarType() != STELLAR_TYPE::MS_LTE_07) (void)m_Star1->SwitchTo(STELLAR_TYPE::MS_LTE_07, true);                              // MS <= 0.7 Msol - switch if necessary
        }
        else {
            if (m_Star1->StellarType() != STELLAR_TYPE::MS_GT_07) (void)m_Star1->SwitchTo(STELLAR_TYPE::MS_GT_07, true);                                // MS > 0.7 Msol - switch if necessary
        }

        // star 2
        if (utils::Compare(omega, m_Star2->OmegaCHE()) >= 0) {                                                                                          // star 2 CH?
            if (m_Star2->StellarType() != STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS) {
                (void)m_Star2->SwitchTo(STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS, true);                                                                    // yes, switch if not already Chemically Homogeneous
                if (OPTIONS->OptionDefaulted("rotational-frequency-2")) m_Star2->SetOmega(omega); }                                                     // set spin to orbital frequency unless user specified
        }
        else if (m_Star2->MZAMS() <= 0.7) {                                                                                                             // no - MS - initial mass determines actual type  (don't use utils::Compare() here)
            if (m_Star2->StellarType() != STELLAR_TYPE::MS_LTE_07) (void)m_Star2->SwitchTo(STELLAR_TYPE::MS_LTE_07, true);                              // MS <= 0.0 Msol - switch if necessary
        }
        else {
            if (m_Star2->StellarType() != STELLAR_TYPE::MS_GT_07) (void)m_Star2->SwitchTo(STELLAR_TYPE::MS_GT_07, true);                                // MS > 0.7 Msol - switch if necessary
        }
        
    }

	double totalMass 					             = m_Star1->Mass() + m_Star2->Mass();
	double reducedMass					             = (m_Star1->Mass() * m_Star2->Mass()) / totalMass;
	m_OrbitalEnergy 			                     = CalculateOrbitalEnergy(reducedMass, totalMass, m_SemiMajorAxis);
	m_OrbitalEnergyPrev 			                 = m_OrbitalEnergy;

	m_OrbitalAngularMomentum 	                     = CalculateOrbitalAngularMomentum(m_Star1->Mass(), m_Star2->Mass(), m_SemiMajorAxis, m_Eccentricity);
	m_OrbitalAngularMomentumPrev 	                 = m_OrbitalAngularMomentum;

    m_Time                                           = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_Dt                                             = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_TimePrev                                       = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_DCOFormationTime                               = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_aMassLossDiff                                  = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_aAblationMassLossDiff                          = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_aMassTransferDiff                              = DEFAULT_INITIAL_DOUBLE_VALUE;

	m_MassTransferTrackerHistory                     = MT_TRACKING::NO_MASS_TRANSFER;
    m_MassTransfer                                   = false;

    m_JLoss                                          = OPTIONS->MassTransferJloss();

	m_FractionAccreted                               = OPTIONS->MassTransferFractionAccreted();

    // Common Envelope
    m_CEDetails.CEEcount                             = 0;
    m_CEDetails.CEEnow                               = false;
    m_CEDetails.doubleCoreCE                         = false;
	m_CEDetails.optimisticCE                         = false;
	m_CEDetails.postCEE.eccentricity                 = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_CEDetails.postCEE.rocheLobe1to2                = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_CEDetails.postCEE.rocheLobe2to1                = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_CEDetails.postCEE.semiMajorAxis                = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_CEDetails.postCEE.semiMajorAxisAfterStage1     = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_CEDetails.preCEE.eccentricity                  = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_CEDetails.preCEE.rocheLobe1to2                 = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_CEDetails.preCEE.rocheLobe2to1                 = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_CEDetails.preCEE.semiMajorAxis                 = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_Flags.stellarMerger                            = false;
    m_Flags.stellarMergerAtBirth                     = false;

	m_Mass1Final                                     = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_Mass2Final                                     = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_MassEnv1                                       = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_MassEnv2                                       = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_ZetaLobe                                       = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_ZetaStar	                                     = DEFAULT_INITIAL_DOUBLE_VALUE;

    // Initialise other parameters to 0
    m_CosIPrime                                      = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_IPrime                                         = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_TimeToCoalescence                              = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_SupernovaState                                 = SN_STATE::NONE;

    m_Flags.mergesInHubbleTime                       = false;
    m_Unbound                                        = false;

    m_SystemicVelocity                               = Vector3d();
    m_NormalizedOrbitalAngularMomentumVector         = Vector3d();
	m_ThetaE                                         = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_PhiE                                           = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_PsiE                                           = DEFAULT_INITIAL_DOUBLE_VALUE;

	m_SynchronizationTimescale1                      = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_SynchronizationTimescale2                      = DEFAULT_INITIAL_DOUBLE_VALUE;
	m_CircularizationTimescale                       = DEFAULT_INITIAL_DOUBLE_VALUE;
    
	// RLOF details
    m_RLOFDetails.experiencedRLOF                    = false;
    m_RLOFDetails.immediateRLOFPostCEE               = false;
    m_RLOFDetails.isRLOF                             = false;
    m_RLOFDetails.simultaneousRLOF                   = false;
    m_RLOFDetails.stableRLOFPostCEE                  = false;

	// RLOF details - properties 1
    m_RLOFDetails.props1.id                          = -1l;

    m_RLOFDetails.props1.stellarType1                = STELLAR_TYPE::NONE;
    m_RLOFDetails.props1.stellarType2                = STELLAR_TYPE::NONE;

    m_RLOFDetails.props1.mass1                       = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_RLOFDetails.props1.mass2                       = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_RLOFDetails.props1.radius1                     = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_RLOFDetails.props1.radius2                     = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_RLOFDetails.props1.starToRocheLobeRadiusRatio1 = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_RLOFDetails.props1.starToRocheLobeRadiusRatio2 = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_RLOFDetails.props1.semiMajorAxis               = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_RLOFDetails.props1.eccentricity                = DEFAULT_INITIAL_DOUBLE_VALUE;
    
    m_RLOFDetails.props1.eventCounter                = DEFAULT_INITIAL_ULONGINT_VALUE;

    m_RLOFDetails.props1.time                        = DEFAULT_INITIAL_DOUBLE_VALUE;
    
    m_RLOFDetails.props1.accretionEfficiency         = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_RLOFDetails.props1.massLossRateFromDonor       = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_RLOFDetails.props1.isRLOF1                     = false;
    m_RLOFDetails.props1.isRLOF2                     = false;

    m_RLOFDetails.props1.isCE                        = false;

	// RLOF details - properties 2
    m_RLOFDetails.props2.id = -1l;

    m_RLOFDetails.props2.stellarType1                = STELLAR_TYPE::NONE;
    m_RLOFDetails.props2.stellarType2                = STELLAR_TYPE::NONE;

    m_RLOFDetails.props2.mass1                       = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_RLOFDetails.props2.mass2                       = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_RLOFDetails.props2.radius1                     = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_RLOFDetails.props2.radius2                     = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_RLOFDetails.props2.starToRocheLobeRadiusRatio1 = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_RLOFDetails.props2.starToRocheLobeRadiusRatio2 = DEFAULT_INITIAL_DOUBLE_VALUE;


    m_RLOFDetails.props2.semiMajorAxis               = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_RLOFDetails.props2.eccentricity                = DEFAULT_INITIAL_DOUBLE_VALUE;
    
    m_RLOFDetails.props2.eventCounter                = DEFAULT_INITIAL_ULONGINT_VALUE;

    m_RLOFDetails.props2.time                        = DEFAULT_INITIAL_DOUBLE_VALUE;
    
    m_RLOFDetails.props2.accretionEfficiency         = DEFAULT_INITIAL_DOUBLE_VALUE;
    m_RLOFDetails.props2.massLossRateFromDonor       = DEFAULT_INITIAL_DOUBLE_VALUE;

    m_RLOFDetails.props2.isRLOF1                     = false;
    m_RLOFDetails.props2.isRLOF2                     = false;

    m_RLOFDetails.props2.isCE                        = false;

    // RLOF details - pre/post-MT props pointers
    m_RLOFDetails.propsPostMT                        = &m_RLOFDetails.props1;
    m_RLOFDetails.propsPreMT                         = &m_RLOFDetails.props2;

    // thresholds flags for system snapshot file
    if (OPTIONS->SystemSnapshotAgeThresholds().size() > 0) {
        m_SystemSnapshotAgeFlags1.assign(OPTIONS->SystemSnapshotAgeThresholds().size(), -1.0);
        m_SystemSnapshotAgeFlags2.assign(OPTIONS->SystemSnapshotAgeThresholds().size(), -1.0);
    }
    if (OPTIONS->SystemSnapshotTimeThresholds().size() > 0) m_SystemSnapshotTimeFlags.assign(OPTIONS->SystemSnapshotTimeThresholds().size(), false);

    // pointers

    m_Donor                                          = nullptr;
    m_Accretor                                       = nullptr;

    m_Supernova                                      = nullptr;
    m_Companion                                      = nullptr;
}


/*
 * Determine the value of the requested property of the binary (parameter p_Property)
 *
 * The property is a boost variant variable, and is one of the following types:
 *
 *      STAR_PROPERTY           - any individual star property
 *      STAR_1_PROPERTY         - property of the primary (m_Star1)
 *      STAR_2_PROPERTY         - property of the secondary (m_Star2)
 *      SUPERNOVA_PROPERTY      - property of the star that has gone supernova
 *      COMPANION_PROPERTY      - property of the companion to the supernova
 *      BINARY_PROPERTY         - property of the binary
 *      PROGRAM_OPTION          - program option
 *
 * This function handles properties of type BINARY_PROPERTY only.
 *
 * This is the function used to retrieve values for properties required to be printed.
 * This allows the composition of the log records to be dynamically modified - this is
 * how we allow users to specify what properties they want recorded in log files.
 *
 * The functional return is the value of the property requested.
 *
 *
 * COMPAS_VARIABLE BinaryPropertyValue(const T_ANY_PROPERTY p_Property) const
 *
 * @param   [IN]    p_Property                  The property for which the value is required
 * @return                                      The value of the requested property
 */
COMPAS_VARIABLE BaseBinaryStar::BinaryPropertyValue(const T_ANY_PROPERTY p_Property) const {

    COMPAS_VARIABLE value;                                                                                              // property value

    BINARY_PROPERTY property = boost::get<BINARY_PROPERTY>(p_Property);                                                 // get the id of the property required

    switch (property) {                                                                                                 // which property?

        case BINARY_PROPERTY::CIRCULARIZATION_TIMESCALE:                            value = CircularizationTimescale();                                         break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_FORMED:                               value = CircumbinaryDiskFormed();                                         break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_FORMATION_TIME:                       value = CircumbinaryDiskFormationTime();                                   break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_MASS_1_AT_FORMATION:                   value = CircumbinaryDiskMass1AtFormation();                                break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_MASS_2_AT_FORMATION:                   value = CircumbinaryDiskMass2AtFormation();                                break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_STELLAR_TYPE_1_AT_FORMATION:           value = CircumbinaryDiskStellarType1AtFormation();                         break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_STELLAR_TYPE_2_AT_FORMATION:           value = CircumbinaryDiskStellarType2AtFormation();                         break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_INITIAL_MASS:                          value = CircumbinaryDiskInitialMass();                                    break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_MASS_RETAINED_1:                      value = CircumbinaryDiskMassRetained1();                                  break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_MASS_RETAINED_2:                      value = CircumbinaryDiskMassRetained2();                                  break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_MASS_SUPPLIED:                        value = CircumbinaryDiskMassSupplied();                                   break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_SEMI_MAJOR_AXIS_PRE:                  value = CircumbinaryDiskSemiMajorAxisPre();                               break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_SEMI_MAJOR_AXIS_POST:                 value = CircumbinaryDiskSemiMajorAxisPost();                              break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_ECCENTRICITY_PRE:                     value = CircumbinaryDiskEccentricityPre();                                break;
        case BINARY_PROPERTY::CIRCUMBINARY_DISK_ECCENTRICITY_POST:                    value = CircumbinaryDiskEccentricityPost();                               break;
        case BINARY_PROPERTY::COMMON_ENVELOPE_AT_LEAST_ONCE:                        value = CEAtLeastOnce();                                                    break;
        case BINARY_PROPERTY::COMMON_ENVELOPE_EVENT_COUNT:                          value = CommonEnvelopeEventCount();                                         break;
        case BINARY_PROPERTY::UNBOUND:                                              value = Unbound();                                                          break;
        case BINARY_PROPERTY::DOUBLE_CORE_COMMON_ENVELOPE:                          value = DoubleCoreCE();                                                     break;
        case BINARY_PROPERTY::DT:                                                   value = Dt();                                                               break;
        case BINARY_PROPERTY::ECCENTRICITY:                                         value = Eccentricity();                                                     break;
        case BINARY_PROPERTY::ECCENTRICITY_AT_DCO_FORMATION:                        value = EccentricityAtDCOFormation();                                       break;
        case BINARY_PROPERTY::ECCENTRICITY_INITIAL:                                 value = EccentricityInitial();                                              break;
        case BINARY_PROPERTY::ECCENTRICITY_POST_COMMON_ENVELOPE:                    value = EccentricityPostCEE();                                              break;
        case BINARY_PROPERTY::ECCENTRICITY_PRE_SUPERNOVA:                           value = EccentricityPreSN();                                                break;
        case BINARY_PROPERTY::ECCENTRICITY_PRE_COMMON_ENVELOPE:                     value = EccentricityPreCEE();                                               break;
        case BINARY_PROPERTY::ERROR:                                                value = Error();                                                            break;
        case BINARY_PROPERTY::EVOL_STATUS:                                          value = EvolutionStatus();                                                  break;
        case BINARY_PROPERTY::ID:                                                   value = ObjectId();                                                         break;
        case BINARY_PROPERTY::IMMEDIATE_RLOF_POST_COMMON_ENVELOPE:                  value = ImmediateRLOFPostCEE();                                             break;
        case BINARY_PROPERTY::MASS_1_POST_COMMON_ENVELOPE:                          value = Mass1PostCEE();                                                     break;
        case BINARY_PROPERTY::MASS_1_PRE_COMMON_ENVELOPE:                           value = Mass1PreCEE();                                                      break;
        case BINARY_PROPERTY::MASS_2_POST_COMMON_ENVELOPE:                          value = Mass2PostCEE();                                                     break;
        case BINARY_PROPERTY::MASS_2_PRE_COMMON_ENVELOPE:                           value = Mass2PreCEE();                                                      break;
        case BINARY_PROPERTY::MASS_ENV_1:                                           value = MassEnv1();                                                         break;
        case BINARY_PROPERTY::MASS_ENV_2:                                           value = MassEnv2();                                                         break;
        case BINARY_PROPERTY::MASSES_EQUILIBRATED:                                  value = MassesEquilibrated();                                               break;
        case BINARY_PROPERTY::MASSES_EQUILIBRATED_AT_BIRTH:                         value = MassesEquilibratedAtBirth();                                        break;
        case BINARY_PROPERTY::MASS_TRANSFER_TRACKER_HISTORY:                        value = MassTransferTrackerHistory();                                       break;
        case BINARY_PROPERTY::MERGES_IN_HUBBLE_TIME:                                value = MergesInHubbleTime();                                               break;
        case BINARY_PROPERTY::OPTIMISTIC_COMMON_ENVELOPE:                           value = OptimisticCommonEnvelope();                                         break;
        case BINARY_PROPERTY::ORBITAL_ANGULAR_MOMENTUM_VECTOR_X:                    value = OrbitalAngularMomentumVectorX();                                    break;
        case BINARY_PROPERTY::ORBITAL_ANGULAR_MOMENTUM_VECTOR_Y:                    value = OrbitalAngularMomentumVectorY();                                    break;
        case BINARY_PROPERTY::ORBITAL_ANGULAR_MOMENTUM_VECTOR_Z:                    value = OrbitalAngularMomentumVectorZ();                                    break;
        case BINARY_PROPERTY::ORBITAL_ANGULAR_VELOCITY:                             value = OrbitalAngularVelocity();                                           break;
        case BINARY_PROPERTY::ORBITAL_VELOCITY_PRE_SUPERNOVA:                       value = OrbitalVelocityPreSN();                                             break;
        case BINARY_PROPERTY::RADIUS_1_POST_COMMON_ENVELOPE:                        value = Radius1PostCEE();                                                   break;
        case BINARY_PROPERTY::RADIUS_1_PRE_COMMON_ENVELOPE:                         value = Radius1PreCEE();                                                    break;
        case BINARY_PROPERTY::RADIUS_2_POST_COMMON_ENVELOPE:                        value = Radius2PostCEE();                                                   break;
        case BINARY_PROPERTY::RADIUS_2_PRE_COMMON_ENVELOPE:                         value = Radius2PreCEE();                                                    break;
        case BINARY_PROPERTY::RANDOM_SEED:                                          value = RandomSeed();                                                       break;
        case BINARY_PROPERTY::RLOF_ACCRETION_EFFICIENCY:                            value = RLOFDetails().propsPostMT->accretionEfficiency;                     break;
        case BINARY_PROPERTY::RLOF_MASS_LOSS_RATE:                                  value = RLOFDetails().propsPostMT->massLossRateFromDonor;                   break;
        case BINARY_PROPERTY::RLOF_MASS_TRANSFER_TIMESCALE:                         value = RLOFDetails().propsPostMT->massTransferTimescale;                   break;
        case BINARY_PROPERTY::RLOF_POST_MT_COMMON_ENVELOPE:                         value = RLOFDetails().propsPostMT->isCE;                                    break;
        case BINARY_PROPERTY::RLOF_POST_MT_ECCENTRICITY:                            value = RLOFDetails().propsPostMT->eccentricity;                            break;
        case BINARY_PROPERTY::RLOF_POST_MT_EVENT_COUNTER:                           value = RLOFDetails().propsPostMT->eventCounter;                            break;
        case BINARY_PROPERTY::RLOF_POST_MT_ID:                                      value = RLOFDetails().propsPostMT->id;                                      break;
        case BINARY_PROPERTY::RLOF_POST_MT_SEMI_MAJOR_AXIS:                         value = RLOFDetails().propsPostMT->semiMajorAxis;                           break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR1_MASS:                              value = RLOFDetails().propsPostMT->mass1;                                   break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR2_MASS:                              value = RLOFDetails().propsPostMT->mass2;                                   break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR1_RADIUS:                            value = RLOFDetails().propsPostMT->radius1;                                 break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR2_RADIUS:                            value = RLOFDetails().propsPostMT->radius2;                                 break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR1_TEFF:                              value = RLOFDetails().propsPostMT->temperature1;                            break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR2_TEFF:                              value = RLOFDetails().propsPostMT->temperature2;                            break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR1_LUM:                               value = RLOFDetails().propsPostMT->luminosity1;                             break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR2_LUM:                               value = RLOFDetails().propsPostMT->luminosity2;                             break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR1_RLOF:                              value = RLOFDetails().propsPostMT->isRLOF1;                                 break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR2_RLOF:                              value = RLOFDetails().propsPostMT->isRLOF2;                                 break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR1_STELLAR_TYPE:                      value = RLOFDetails().propsPostMT->stellarType1;                            break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR1_STELLAR_TYPE_NAME:                 value = STELLAR_TYPE_LABEL.at(RLOFDetails().propsPostMT->stellarType1);     break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR2_STELLAR_TYPE:                      value = RLOFDetails().propsPostMT->stellarType2;                            break;
        case BINARY_PROPERTY::RLOF_POST_MT_STAR2_STELLAR_TYPE_NAME:                 value = STELLAR_TYPE_LABEL.at(RLOFDetails().propsPostMT->stellarType2);     break;
        case BINARY_PROPERTY::RLOF_POST_STEP_STAR_TO_ROCHE_LOBE_RADIUS_RATIO_1:     value = RLOFDetails().propsPostMT->starToRocheLobeRadiusRatio1;             break;
        case BINARY_PROPERTY::RLOF_POST_STEP_STAR_TO_ROCHE_LOBE_RADIUS_RATIO_2:     value = RLOFDetails().propsPostMT->starToRocheLobeRadiusRatio2;             break;
        case BINARY_PROPERTY::RLOF_PRE_MT_ECCENTRICITY:                             value = RLOFDetails().propsPreMT->eccentricity;                             break;
        case BINARY_PROPERTY::RLOF_PRE_MT_SEMI_MAJOR_AXIS:                          value = RLOFDetails().propsPreMT->semiMajorAxis;                            break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR1_MASS:                               value = RLOFDetails().propsPreMT->mass1;                                    break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR2_MASS:                               value = RLOFDetails().propsPreMT->mass2;                                    break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR1_RADIUS:                             value = RLOFDetails().propsPreMT->radius1;                                  break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR2_RADIUS:                             value = RLOFDetails().propsPreMT->radius2;                                  break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR1_TEFF:                               value = RLOFDetails().propsPreMT->temperature1;                             break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR2_TEFF:                               value = RLOFDetails().propsPreMT->temperature2;                             break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR1_LUM:                                value = RLOFDetails().propsPreMT->luminosity1;                              break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR2_LUM:                                value = RLOFDetails().propsPreMT->luminosity2;                              break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR1_RLOF:                               value = RLOFDetails().propsPreMT->isRLOF1;                                  break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR2_RLOF:                               value = RLOFDetails().propsPreMT->isRLOF2;                                  break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR1_STELLAR_TYPE:                       value = RLOFDetails().propsPreMT->stellarType1;                             break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR1_STELLAR_TYPE_NAME:                  value = STELLAR_TYPE_LABEL.at(RLOFDetails().propsPreMT->stellarType1);      break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR2_STELLAR_TYPE:                       value = RLOFDetails().propsPreMT->stellarType2;                             break;
        case BINARY_PROPERTY::RLOF_PRE_MT_STAR2_STELLAR_TYPE_NAME:                  value = STELLAR_TYPE_LABEL.at(RLOFDetails().propsPreMT->stellarType2);      break;
        case BINARY_PROPERTY::RLOF_PRE_STEP_STAR_TO_ROCHE_LOBE_RADIUS_RATIO_1:      value = RLOFDetails().propsPreMT->starToRocheLobeRadiusRatio1;              break;
        case BINARY_PROPERTY::RLOF_PRE_STEP_STAR_TO_ROCHE_LOBE_RADIUS_RATIO_2:      value = RLOFDetails().propsPreMT->starToRocheLobeRadiusRatio2;              break;
        case BINARY_PROPERTY::RLOF_SECONDARY_POST_COMMON_ENVELOPE:                  value = RLOFSecondaryPostCEE();                                             break;
        case BINARY_PROPERTY::RLOF_TIME_POST_MT:                                    value = RLOFDetails().propsPreMT->time;                                     break;
        case BINARY_PROPERTY::RLOF_TIME_PRE_MT:                                     value = RLOFDetails().propsPreMT->timePrev;                                 break;
        case BINARY_PROPERTY::ROCHE_LOBE_RADIUS_1:                                  value = RocheLobeRadius1();                                                 break;
        case BINARY_PROPERTY::ROCHE_LOBE_RADIUS_1_POST_COMMON_ENVELOPE:             value = RocheLobe1to2PostCEE();                                             break;
        case BINARY_PROPERTY::ROCHE_LOBE_RADIUS_1_PRE_COMMON_ENVELOPE:              value = RocheLobe1to2PreCEE();                                              break;
        case BINARY_PROPERTY::ROCHE_LOBE_RADIUS_2:                                  value = RocheLobeRadius2();                                                 break;
        case BINARY_PROPERTY::ROCHE_LOBE_RADIUS_2_POST_COMMON_ENVELOPE:             value = RocheLobe2to1PostCEE();                                             break;
        case BINARY_PROPERTY::ROCHE_LOBE_RADIUS_2_PRE_COMMON_ENVELOPE:              value = RocheLobe2to1PreCEE();                                              break;
        case BINARY_PROPERTY::SEMI_MAJOR_AXIS_AT_DCO_FORMATION:                     value = SemiMajorAxisAtDCOFormation();                                      break;
        case BINARY_PROPERTY::SEMI_MAJOR_AXIS_INITIAL:                              value = SemiMajorAxisInitial();                                             break;
        case BINARY_PROPERTY::SEMI_MAJOR_AXIS_POST_COMMON_ENVELOPE:                 value = SemiMajorAxisPostCEE();                                             break;
        case BINARY_PROPERTY::SEMI_MAJOR_AXIS_POST_STAGE_1_CE:                      value = SemiMajorAxisAfterStage1CEE();
                               break;
        case BINARY_PROPERTY::SEMI_MAJOR_AXIS_PRE_SUPERNOVA:                        value = SemiMajorAxisPreSN();                                               break;
        case BINARY_PROPERTY::SEMI_MAJOR_AXIS_PRE_SUPERNOVA_RSOL:                   value = SemiMajorAxisPreSN() * AU_TO_RSOL;                                  break;
        case BINARY_PROPERTY::SEMI_MAJOR_AXIS_PRE_COMMON_ENVELOPE:                  value = SemiMajorAxisPreCEE();                                              break;
        case BINARY_PROPERTY::SEMI_MAJOR_AXIS:                                      value = SemiMajorAxis();                                                    break;
        case BINARY_PROPERTY::SEMI_MAJOR_AXIS_RSOL:                                 value = SemiMajorAxis() * AU_TO_RSOL;                                       break;
        case BINARY_PROPERTY::SIMULTANEOUS_RLOF:                                    value = SimultaneousRLOF();                                                 break;
        case BINARY_PROPERTY::STABLE_RLOF_POST_COMMON_ENVELOPE:                     value = StableRLOFPostCEE();                                                break;
        case BINARY_PROPERTY::STAR_TO_ROCHE_LOBE_RADIUS_RATIO_1:                    value = StarToRocheLobeRadiusRatio1();                                      break;
        case BINARY_PROPERTY::STAR_TO_ROCHE_LOBE_RADIUS_RATIO_2:                    value = StarToRocheLobeRadiusRatio2();                                      break;
        case BINARY_PROPERTY::STELLAR_MERGER:                                       value = StellarMerger();                                                    break;
        case BINARY_PROPERTY::STELLAR_MERGER_AT_BIRTH:                              value = StellarMergerAtBirth();                                             break;
        case BINARY_PROPERTY::STELLAR_TYPE_1_POST_COMMON_ENVELOPE:                  value = StellarType1PostCEE();                                              break;
        case BINARY_PROPERTY::STELLAR_TYPE_1_PRE_COMMON_ENVELOPE:                   value = StellarType1PreCEE();                                               break;
        case BINARY_PROPERTY::STELLAR_TYPE_2_POST_COMMON_ENVELOPE:                  value = StellarType2PostCEE();                                              break;
        case BINARY_PROPERTY::STELLAR_TYPE_2_PRE_COMMON_ENVELOPE:                   value = StellarType2PreCEE();                                               break;
        case BINARY_PROPERTY::STELLAR_TYPE_NAME_1_POST_COMMON_ENVELOPE:             value = STELLAR_TYPE_LABEL.at(StellarType1PostCEE());                       break;
        case BINARY_PROPERTY::STELLAR_TYPE_NAME_1_PRE_COMMON_ENVELOPE:              value = STELLAR_TYPE_LABEL.at(StellarType1PreCEE());                        break;
        case BINARY_PROPERTY::STELLAR_TYPE_NAME_2_POST_COMMON_ENVELOPE:             value = STELLAR_TYPE_LABEL.at(StellarType2PostCEE());                       break;
        case BINARY_PROPERTY::STELLAR_TYPE_NAME_2_PRE_COMMON_ENVELOPE:              value = STELLAR_TYPE_LABEL.at(StellarType2PreCEE());                        break;
        case BINARY_PROPERTY::SUPERNOVA_ORBIT_INCLINATION_ANGLE:                    value = SN_OrbitInclinationAngle();                                         break;
        case BINARY_PROPERTY::SUPERNOVA_STATE:                                      value = SN_State();                                                         break;
        case BINARY_PROPERTY::SYNCHRONIZATION_TIMESCALE_1:                          value = SynchronizationTimescale1();                                        break;
        case BINARY_PROPERTY::SYNCHRONIZATION_TIMESCALE_2:                          value = SynchronizationTimescale2();                                        break;
        case BINARY_PROPERTY::SYSTEMIC_SPEED:                                       value = SystemicSpeed();                                                    break;
        case BINARY_PROPERTY::SYSTEMIC_VELOCITY_X:                                  value = SystemicVelocityX();                                                break;
        case BINARY_PROPERTY::SYSTEMIC_VELOCITY_Y:                                  value = SystemicVelocityY();                                                break;
        case BINARY_PROPERTY::SYSTEMIC_VELOCITY_Z:                                  value = SystemicVelocityZ();                                                break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_10_1:                     std::tie(value, std::ignore, std::ignore, std::ignore) = ImKnm1_tidal();    break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_12_1:                     std::tie(std::ignore, value, std::ignore, std::ignore) = ImKnm1_tidal();    break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_22_1:                     std::tie(std::ignore, std::ignore, value, std::ignore) = ImKnm1_tidal();    break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_32_1:                     std::tie(std::ignore, std::ignore, std::ignore, value) = ImKnm1_tidal();    break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_10_2:                     std::tie(value, std::ignore, std::ignore, std::ignore) = ImKnm2_tidal();    break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_12_2:                     std::tie(std::ignore, value, std::ignore, std::ignore) = ImKnm2_tidal();    break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_22_2:                     std::tie(std::ignore, std::ignore, value, std::ignore) = ImKnm2_tidal();    break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_32_2:                     std::tie(std::ignore, std::ignore, std::ignore, value) = ImKnm2_tidal();    break;        
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_10_EQ_1:                  std::tie(value, std::ignore, std::ignore, std::ignore) = ImKnm1_tidal_eq(); break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_12_EQ_1:                  std::tie(std::ignore, value, std::ignore, std::ignore) = ImKnm1_tidal_eq(); break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_22_EQ_1:                  std::tie(std::ignore, std::ignore, value, std::ignore) = ImKnm1_tidal_eq(); break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_32_EQ_1:                  std::tie(std::ignore, std::ignore, std::ignore, value) = ImKnm1_tidal_eq(); break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_10_EQ_2:                  std::tie(value, std::ignore, std::ignore, std::ignore) = ImKnm2_tidal_eq(); break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_12_EQ_2:                  std::tie(std::ignore, value, std::ignore, std::ignore) = ImKnm2_tidal_eq(); break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_22_EQ_2:                  std::tie(std::ignore, std::ignore, value, std::ignore) = ImKnm2_tidal_eq(); break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_32_EQ_2:                  std::tie(std::ignore, std::ignore, std::ignore, value) = ImKnm2_tidal_eq(); break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_10_DYN_1:                 std::tie(value, std::ignore, std::ignore, std::ignore) = ImKnm1_tidal_dyn();break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_12_DYN_1:                 std::tie(std::ignore, value, std::ignore, std::ignore) = ImKnm1_tidal_dyn();break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_22_DYN_1:                 std::tie(std::ignore, std::ignore, value, std::ignore) = ImKnm1_tidal_dyn();break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_32_DYN_1:                 std::tie(std::ignore, std::ignore, std::ignore, value) = ImKnm1_tidal_dyn();break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_10_DYN_2:                 std::tie(value, std::ignore, std::ignore, std::ignore) = ImKnm2_tidal_dyn();break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_12_DYN_2:                 std::tie(std::ignore, value, std::ignore, std::ignore) = ImKnm2_tidal_dyn();break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_22_DYN_2:                 std::tie(std::ignore, std::ignore, value, std::ignore) = ImKnm2_tidal_dyn();break;
        case BINARY_PROPERTY::TIDAL_POTENTIAL_LOVE_NUMBER_32_DYN_2:                 std::tie(std::ignore, std::ignore, std::ignore, value) = ImKnm2_tidal_dyn();break;
        case BINARY_PROPERTY::TIME:                                                 value = Time();                                                             break;
        case BINARY_PROPERTY::TIME_TO_COALESCENCE:                                  value = TimeToCoalescence();                                                break;
        case BINARY_PROPERTY::TOTAL_ANGULAR_MOMENTUM:                               value = TotalAngularMomentum();                                             break;
        case BINARY_PROPERTY::TOTAL_ENERGY:                                         value = TotalEnergy();                                                      break;
        case BINARY_PROPERTY::ZETA_LOBE:                                            value = ZetaLobe();                                                         break;
        case BINARY_PROPERTY::ZETA_STAR:                                            value = ZetaStar();                                                         break;

        default:                                                                                                        // unexpected binary property
            // the only ways this can happen are if someone added a binary property (into BINARY_PROPERTY),
            // or allowed users to specify a binary property (via the logfile definitions file), and it isn't
            // accounted for in this code.  We should not default here, with or without a warning - this is a
            // code defect, so we flag it as an error and that will result in termination of the evolution of
            // the binary.
            // The correct fix for this is to add code for the missing property, or prevent it from being 
            // specified in the logfile definitions file.

            THROW_ERROR(ERROR::UNEXPECTED_BINARY_PROPERTY);                                                             // throw error
    }

    return value;
}


/*
 * Determine the value of the requested property of the binary (parameter p_Property)
 *
 * The property is a boost variant variable, and is one of the following types:
 *
 *      STAR_PROPERTY           - any individual star property
 *      STAR_1_PROPERTY         - property of the primary (m_Star1)
 *      STAR_2_PROPERTY         - property of the secondary (m_Star2)
 *      SUPERNOVA_PROPERTY      - property of the star that has gone supernova
 *      COMPANION_PROPERTY      - property of the companion to the supernova
 *      BINARY_PROPERTY         - property of the binary
 *      PROGRAM_OPTION          - program option
 * 
 * This function handles properties of type:
 * 
 *    STAR_1_PROPERTY, STAR_2_PROPERTY, SUPERNOVA_PROPERTY, COMPANION_PROPERTY, BINARY_PROPERTY, PROGRAM_OPTION
 * 
 * only - anything else will result in an error being thrown and the evolution of the star (or binary)
 * terminated.
 * 
 * This function calls the appropriate helper function to retrieve the value.
 *
 * This is the function used to retrieve values for properties required to be printed.
 * This allows the composition of the log records to be dynamically modified - this is
 * how we allow users to specify what properties they want recorded in log files.
 *
 * The functional return is the value of the property requested. 
 *
 *
 * COMPAS_VARIABLE PropertyValue(const T_ANY_PROPERTY p_Property) const
 *
 * @param   [IN]    p_Property                  The property for which the value is required
 * @return                                      The value of the requested property
 */
COMPAS_VARIABLE BaseBinaryStar::PropertyValue(const T_ANY_PROPERTY p_Property) const {

    COMPAS_VARIABLE value;                                                                                              // property value

    switch (boost::apply_visitor(VariantPropertyType(), p_Property)) {                                                  // which property type?

        case ANY_PROPERTY_TYPE::T_BINARY_PROPERTY:                                                                      // BSE binary star property
            value = BinaryPropertyValue(p_Property);                                                                    // get the value
            break;

        case ANY_PROPERTY_TYPE::T_STAR_1_PROPERTY:                                                                      // star 1 of BSE binary star property
            if (m_Star1) value = m_Star1->StellarPropertyValue(p_Property);                                             // if have pointer to primary, get the value
            break;

        case ANY_PROPERTY_TYPE::T_STAR_2_PROPERTY:                                                                      // star 2 of BSE binary star property
            if (m_Star2) value = m_Star2->StellarPropertyValue(p_Property);                                             // if have pointer to secondary, get the value
            break;

        case ANY_PROPERTY_TYPE::T_SUPERNOVA_PROPERTY:                                                                   // supernova star of BSE binary star property
            if (m_Supernova) value = m_Supernova->StellarPropertyValue(p_Property);                                     // if have pointer to supernova, get the value
            break;

        case ANY_PROPERTY_TYPE::T_COMPANION_PROPERTY:                                                                   // companion star of BSE binary star property
            if (m_Companion) value = m_Companion->StellarPropertyValue(p_Property);                                     // if have pointer to companion, get the value
            break;

        case ANY_PROPERTY_TYPE::T_PROGRAM_OPTION:                                                                       // program option
            value = OPTIONS->OptionValue(p_Property);                                                                   // get the value
            break;

        default:                                                                                                        // unexpected binary property type
            // the only ways this can happen are if someone added a stellar type property (into ANY_PROPERTY_TYPE)
            // and it isn't accounted for in this code, or if there is a defect in the code that causes
            // this function to be called with a bad parameter.  We should not default here, with or without a
            // warning - this is a code defect, so we flag it as an error and that will result in termination of
            // the evolution of the binary.
            // The correct fix for this is to add code for the missing property type or find and fix the code defect.

            THROW_ERROR(ERROR::UNEXPECTED_BINARY_PROPERTY_TYPE);                                                        // throw error
    }

    return value;
}


/*
 * Determines if the binary contains only one star which is one of a list of stellar types passed
 *
 *
 * bool HasOnlyOneOf(STELLAR_TYPE_LIST p_List)
 *
 * @param   [IN]    p_List                      List of stellar types
 * @return                                      Boolean - true if only one of the stars of the binary is in list, false if neither or both
 */
bool BaseBinaryStar::HasOnlyOneOf(STELLAR_TYPE_LIST p_List) const {
    int matchCount = 0;
    for (auto elem: p_List) {
        if (m_Star1->StellarType() == elem) matchCount++;
        if (m_Star2->StellarType() == elem) matchCount++;
    }
    return matchCount == 1;
}


/*
 * Determines if the binary contains at least one star which is one of a list of stellar types passed
 *
 *
 * bool HasOneOf(STELLAR_TYPE_LIST p_List)
 *
 * @param   [IN]    p_List                      List of stellar types
 * @return                                      Boolean - true if one of the stars of the binary is in list, false if not
 */
bool BaseBinaryStar::HasOneOf(STELLAR_TYPE_LIST p_List) const {
    for (auto elem: p_List) {
        if ((m_Star1->StellarType() == elem) || (m_Star2->StellarType() == elem)) return true;
    }
	return false;
}


/*
 * Determines if the binary contains two stars from the list of stellar types passed
 *
 *
 * bool HasTwoOf(STELLAR_TYPE_LIST p_List)
 *
 * @param   [IN]    p_List                      List of stellar types
 * @return                                      Boolean - true if both of the stars of the binary are in list, false if not
 */
bool BaseBinaryStar::HasTwoOf(STELLAR_TYPE_LIST p_List) const {
    int matchCount = 0;
    for (auto elem: p_List) {
        if (m_Star1->StellarType() == elem) matchCount++;
        if (m_Star2->StellarType() == elem) matchCount++;
        if (matchCount > 1) return true;
    }
	return false;
}

/*
 * Determines if the binary is a high-mass XRB candidate (one compact object with a companion at >80% Roche lobe filling)
 *
 *
 * bool IsHMXRBinary()
 * @return                                      Boolean - true if the binary is a HMXRB candidate
 *
 */
bool BaseBinaryStar::IsHMXRBinary() const {
    if (HasOnlyOneOf({STELLAR_TYPE::NEUTRON_STAR, STELLAR_TYPE::BLACK_HOLE})){
        if (m_Star1->StellarType() < STELLAR_TYPE::NEUTRON_STAR && utils::Compare(StarToRocheLobeRadiusRatio1(), MIN_HMXRB_STAR_TO_ROCHE_LOBE_RADIUS_RATIO) > 0) return true;
        if (m_Star2->StellarType() < STELLAR_TYPE::NEUTRON_STAR && utils::Compare(StarToRocheLobeRadiusRatio2(), MIN_HMXRB_STAR_TO_ROCHE_LOBE_RADIUS_RATIO) > 0) return true;
    }
    return false;
}


/*
 * Write RLOF parameters to RLOF logfile if RLOF printing is enabled and at least one of the stars is in RLOF
 * and / or HMXRBs are being printed and IsHMXRBinary is true
 *
 *
 * bool PrintRLOFParameters(const RLOF_RECORD_TYPE p_RecordType)
 * 
 * @param   [IN]    p_RecordType                Record type to be written
 * @return                                      Boolean status (true = success, false = failure)
 * 
 */
bool BaseBinaryStar::PrintRLOFParameters(const RLOF_RECORD_TYPE p_RecordType) {

    bool ok = true;

    if (!OPTIONS->RLOFPrinting()) return ok;                            // do not print if printing option off

    StashRLOFProperties(MT_TIMING::POST_MT);                            // stash properties immediately post-Mass Transfer 

    if (m_Star1->IsRLOF() || m_Star2->IsRLOF()) {                       // print if either star is in RLOF
        m_RLOFDetails.propsPostMT->eventCounter += 1;                   // every time we print a MT event happened, increment counter
        ok = LOGGING->LogRLOFParameters(this, p_RecordType);            // yes - write to log file
    }

    if (OPTIONS->HMXRBinaries()) {
        if (IsHMXRBinary()) {                                           // print if star is HMXRB candidate
            ok = LOGGING->LogRLOFParameters(this, p_RecordType); 
        }
    }

    return ok;
}


/*
 * Squirrel RLOF properties away
 *
 * Various binary property values are stashed into either the m_RLOFDetails.propsPreMT or 
 * m_RLOFDetails.propsPostMT struct for use/printing later. 
 * The switch is so that pre-MT props store the binary state immediately before EvaluateBinary(),
 * to avoid recording problems when a stellar type changes twice in one timestep.
 *
 * void StashRLOFProperties()
 *
 * @param   [IN]    p_Which                     MT_TIMING (PRE_MT or POST_MT)
 */
void BaseBinaryStar::StashRLOFProperties(const MT_TIMING p_Which) {

    if (!OPTIONS->RLOFPrinting()) return;                                                       // nothing to do

    // set whether to update pre-MT or post-MT parameters depending on input argument
    RLOFPropertiesT* rlofPropertiesToReset = (p_Which == MT_TIMING::PRE_MT) ? m_RLOFDetails.propsPreMT : m_RLOFDetails.propsPostMT;

    // update properties for appropriate timestep
    rlofPropertiesToReset->id                          = m_ObjectId;
    rlofPropertiesToReset->mass1                       = m_Star1->Mass();
    rlofPropertiesToReset->mass2                       = m_Star2->Mass();
    rlofPropertiesToReset->radius1                     = m_Star1->Radius();
    rlofPropertiesToReset->radius2                     = m_Star2->Radius();
    rlofPropertiesToReset->starToRocheLobeRadiusRatio1 = StarToRocheLobeRadiusRatio1();
    rlofPropertiesToReset->starToRocheLobeRadiusRatio2 = StarToRocheLobeRadiusRatio2();
    rlofPropertiesToReset->stellarType1                = m_Star1->StellarType();
    rlofPropertiesToReset->stellarType2                = m_Star2->StellarType();
    rlofPropertiesToReset->eccentricity                = m_Eccentricity;
    rlofPropertiesToReset->semiMajorAxis               = m_SemiMajorAxis * AU_TO_RSOL;          // semi-major axis - change units to Rsol
    rlofPropertiesToReset->time                        = m_Time;
    rlofPropertiesToReset->timePrev                    = m_TimePrev;
    rlofPropertiesToReset->isRLOF1                     = m_Star1->IsRLOF();
    rlofPropertiesToReset->isRLOF2                     = m_Star2->IsRLOF();
    rlofPropertiesToReset->isCE                        = m_CEDetails.CEEnow;
    rlofPropertiesToReset->massLossRateFromDonor       = m_MassLossRateInRLOF;
    rlofPropertiesToReset->accretionEfficiency         = m_FractionAccreted;
    rlofPropertiesToReset->massTransferTimescale       = m_MassTransferTimescale;
    rlofPropertiesToReset->temperature1                = m_Star1->Temperature();
    rlofPropertiesToReset->temperature2                = m_Star2->Temperature();
    rlofPropertiesToReset->luminosity1                 = m_Star1->Luminosity();
    rlofPropertiesToReset->luminosity2                 = m_Star2->Luminosity();
}


/*
 * Calculate (or set) pre common envelope values for the binary:
 *
 *    m_CommonEnvelopeDetails.preCEE.eccentricity
 *    m_CommonEnvelopeDetails.preCEE.semiMajorAxis
 *    m_CommonEnvelopeDetails.preCEE.rocheLobe1to2
 *    m_CommonEnvelopeDetails.preCEE.rocheLobe2to1
 *
 *
 * void SetPreCEEValues(const double p_SemiMajorAxis,
 *                      const double p_Eccentricity,
 *                      const double p_RocheLobe1to2,
 *                      const double p_RocheLobe2to1)
 *
 * @param   [IN]    p_SemiMajorAxis             pre CEE semi-major axis in Rsol
 * @param   [IN]    p_Eccentricity              pre CEE eccentricity
 * @param   [IN]    p_RocheLobe1to2             pre CEE Roche Lobe radius in Rsol as seen by star1
 * @param   [IN]    p_RocheLobe2to1             pre CEE Roche Lobe radius in Rsol as seen by star2
 */
void BaseBinaryStar::SetPreCEEValues(const double p_SemiMajorAxis,
                                     const double p_Eccentricity,
                                     const double p_RocheLobe1to2,
                                     const double p_RocheLobe2to1) {

	m_CEDetails.preCEE.semiMajorAxis = p_SemiMajorAxis;
	m_CEDetails.preCEE.eccentricity  = p_Eccentricity;
	m_CEDetails.preCEE.rocheLobe1to2 = p_RocheLobe1to2;
	m_CEDetails.preCEE.rocheLobe2to1 = p_RocheLobe2to1;
}


/*
 * Calculate (or set) post common envelope values for the binary:
 *
 *    m_CommonEnvelopeDetails.postCEE.eccentricity
 *    m_CommonEnvelopeDetails.postCEE.semiMajorAxis
 *    m_CommonEnvelopeDetails.postCEE.semiMajorAxisAfterStage1
 *    m_CommonEnvelopeDetails.postCEE.rocheLobe1to2
 *    m_CommonEnvelopeDetails.postCEE.rocheLobe2to1
 *    m_RLOFDetails.immediateRLOFPostCEE
 *
 *
 * void SetPostCEEValues(const double p_SemiMajorAxis,
 *                       const double p_SemiMajorAxisAfterStage1,
 *                       const double p_Eccentricity,
 *                       const double p_RocheLobe1to2,
 *                       const double p_RocheLobe2to1)
 *
 * @param   [IN]    p_SemiMajorAxis             post CEE semi-major axis in Rsol
 * @param   [IN]    p_SemiMajorAxisAfterStage1   semi-major axis in Rsol after step 1 of 2-stage CE (should be 0.0 for alpha-lambda CE)
 * @param   [IN]    p_Eccentricity              post CEE eccentricity
 * @param   [IN]    p_RocheLobe1to2             post CEE Roche Lobe radius in Rsol as seen by star1
 * @param   [IN]    p_RocheLobe2to1             post CEE Roche Lobe radius in Rsol as seen by star2
 */
void BaseBinaryStar::SetPostCEEValues(const double p_SemiMajorAxis,
                                      const double p_SemiMajorAxisAfterStage1,
                                      const double p_Eccentricity,
                                      const double p_RocheLobe1to2,
                                      const double p_RocheLobe2to1) {

	m_CEDetails.postCEE.semiMajorAxis = p_SemiMajorAxis;
    m_CEDetails.postCEE.semiMajorAxisAfterStage1 = p_SemiMajorAxisAfterStage1;
    m_CEDetails.postCEE.eccentricity  = p_Eccentricity;
	m_CEDetails.postCEE.rocheLobe1to2 = p_RocheLobe1to2;
	m_CEDetails.postCEE.rocheLobe2to1 = p_RocheLobe2to1;

    if (utils::Compare(m_Star1->RadiusPostCEE(), m_CEDetails.postCEE.rocheLobe1to2) >= 0 ||         // Check for RLOF immediately after the CEE
        utils::Compare(m_Star2->RadiusPostCEE(), m_CEDetails.postCEE.rocheLobe2to1) >= 0) {
        m_RLOFDetails.immediateRLOFPostCEE = true;
    }
}


/*
 * Calculate the time to coalescence for a binary with arbitrary eccentricity
 *
 * Mandel 2021 https://iopscience.iop.org/article/10.3847/2515-5172/ac2d35, eq 5
 * 
 * Accurate to within 3% over the full range of initial eccentricities up to 0.99999
 * Will return time = 0.0 for eccentricities < 0.0 and >= 1.0
 *
 *
 * double CalculateTimeToCoalescence(const double p_SemiMajorAxis,
 *                                   const double p_Eccentricity,
 *                                   const double p_Mass1,
 *                                   const double p_Mass2)
 *
 * @param   [IN]    p_SemiMajorAxis             Initial semi-major axis in SI units
 * @param   [IN]    p_Eccentricity              Initial eccentricity
 * @param   [IN]    p_Mass1                     Primary mass in SI units
 * @param   [IN]    p_Mass2                     Secondary mass in SI units
 * @return                                      Time to coalescence in SI units (s): returns 0.0 if p_Eccentricity < 0 or p_Eccentricity >= 1
 */
double BaseBinaryStar::CalculateTimeToCoalescence(const double p_SemiMajorAxis,
                                                  const double p_Eccentricity,
                                                  const double p_Mass1,
                                                  const double p_Mass2) const {

    if (p_Eccentricity < 0.0 || p_Eccentricity >= 1.0) return 0.0;                                      // save some cpu cycles...

    // pow() is slow - use multiplication where possible

    // calculate time for a circular binary to merge - Mandel 2021, eq 2
    double numerator   = 5.0 * C * C * C * C * C * p_SemiMajorAxis * p_SemiMajorAxis * p_SemiMajorAxis * p_SemiMajorAxis;
    double denominator = 256.0 * G * G * G * p_Mass1 * p_Mass2 * (p_Mass1 + p_Mass2);

    double tC = numerator / denominator;                                                                // time for a circular binary to merge

    if (utils::Compare(p_Eccentricity, 0.0) > 0) {                                                      // eccentricity > 0.0?
                                                                                                        // yes - not circular
        // calculate time for eccentric binary to merge - Mandel 2021, eq 5
        double e0     = p_Eccentricity;
        double e0_10  = e0 * e0 * e0 * e0 * e0 * e0 * e0 * e0 * e0 * e0;
        double e0_20  = e0_10 * e0_10;
        double e0_100 = e0_10 * e0_10 * e0_10 * e0_10 * e0_10 * e0_10 * e0_10 * e0_10 * e0_10 * e0_10;
        double f      = 1.0 - (e0 * e0);
        double f_3    = f * f * f;
    
        tC = f <= 0.0 ? 0.0 : tC * (1.0 + 0.27 * e0_10 + 0.33 * e0_20 + 0.2 * e0_100) * f_3 * std::sqrt(f);  // check f <= 0.0 just in case a rounding error hurts us
    }

    return tC;
}


/*
 * Resolve coalescence of the binary
 *
 * Calculates:
 *
 *   - time to coaslescence
 *   - whether the binary merges within hubble time
 *
 * Records details of binaries that merge within hubble time
 *
 * void ResolveCoalescence()
 */
void BaseBinaryStar::ResolveCoalescence() {

    // Calculate the time for the binary to coalesce due to emission of gravitational radiation.

    // define DCO formation to be now
    m_SemiMajorAxisAtDCOFormation = m_SemiMajorAxis;
    m_EccentricityAtDCOFormation  = m_Eccentricity;

    double tC           = CalculateTimeToCoalescence(m_SemiMajorAxis * AU, m_Eccentricity, m_Star1->Mass() * MSOL_TO_KG, m_Star2->Mass() * MSOL_TO_KG);
    m_TimeToCoalescence = (tC / SECONDS_IN_YEAR) * YEAR_TO_MYR;                             // coalescence time in Myr

    m_Flags.mergesInHubbleTime = utils::Compare(tC, HUBBLE_TIME) < 0 ? true : false;

    if (!IsUnbound()) (void)PrintDoubleCompactObjects();                                    // print (log) double compact object details
}


/*
 * Calculate the change in eccentricity based on secular equations for tidal evolution given the tidal Love number
 * Zahn, 1977, Eq. (3.7)
 *
 *
 * double CalculateDEccentricityTidalDt(const DBL_DBL_DBL_DBL p_ImKnm, const BinaryConstituentStar* p_Star)
 *
 * @param   [IN]    p_ImKnm                     Imaginary [(1,0), (1,2), (2,2), (3,2)] components of the potential tidal Love number of star (unitless)
 * @param   [IN]    p_Star                      Star for which impact on eccentricity is to be calculated
 * @return                                      Change in Eccentricity for binary (1/yr)
 */    
double BaseBinaryStar::CalculateDEccentricityTidalDt(const DBL_DBL_DBL_DBL p_ImKnm, const BinaryConstituentStar* p_Star) {
    
    double massStar      = p_Star->Mass();
    double radiusStar    = p_Star->Radius();
    double massCompanion = p_Star == m_Star1 ? m_Star2->Mass() : m_Star1->Mass();

    double ImK10, ImK12, ImK22, ImK32;
    std::tie(ImK10, ImK12, ImK22, ImK32) = p_ImKnm;

    double R1_AU       = radiusStar * RSOL_TO_AU;
    double R1_over_a   = R1_AU / m_SemiMajorAxis;
    double R1_over_a_8 = R1_over_a * R1_over_a * R1_over_a * R1_over_a * R1_over_a * R1_over_a * R1_over_a * R1_over_a;
    
    // No need to ignore quadratic e order terms during (super) synchronous rotation, since this formula is already linear in eccentricity
    return -(3.0 / 4.0) * (m_Eccentricity / OrbitalAngularVelocity()) * (1.0 + (massCompanion / massStar)) * (G_AU_Msol_yr * massCompanion / R1_AU / R1_AU / R1_AU) * R1_over_a_8 * ((3.0 * ImK10 / 2.0) - (ImK12 / 4.0) - ImK22 + (49.0 * ImK32 / 4.0));
}


/*
 * Calculate the change in spin based on secular equations for tidal evolution given the tidal Love number
 * Zahn, 1977, Eq. (3.8)
 *
 *
 * double CalculateDOmegaTidalDt(const DBL_DBL_DBL_DBL p_ImKnm, const BinaryConstituentStar* p_Star)
 *
 * @param   [IN]    p_ImKnm                     Imaginary [(1,0), (1,2), (2,2), (3,2)] components of the potential tidal Love number of star (unitless)
 * @param   [IN]    p_Star                      Star for which impact on spin is to be calculated
 * @return                                      Change in Omega for star (1/yr/yr)
 */    
double BaseBinaryStar::CalculateDOmegaTidalDt(const DBL_DBL_DBL_DBL p_ImKnm, const BinaryConstituentStar* p_Star) {
 
    double MoIstar       = p_Star->CalculateMomentOfInertiaAU();
    double radiusStar    = p_Star->Radius();
    double massCompanion = p_Star == m_Star1 ? m_Star2->Mass() : m_Star1->Mass();

    double e2 = m_Eccentricity * m_Eccentricity;
    double e4 = e2 * e2;
    double e6 = e4 * e2;

    double ImK10, ImK12, ImK22, ImK32;
    std::tie(ImK10, ImK12, ImK22, ImK32) = p_ImKnm;

    double R1_AU       = radiusStar * RSOL_TO_AU;
    double R1_over_a   = R1_AU / m_SemiMajorAxis;
    double R1_over_a_6 = R1_over_a * R1_over_a * R1_over_a * R1_over_a * R1_over_a * R1_over_a;
    double e2_spin_term = e2 *  ((ImK12 / 4.0) - (5.0 * ImK22) + (49.0 * ImK32 / 4.0));

    double pseudo_sync_limit = OrbitalAngularVelocity() * (1.0 + (15.0 / 2.0) * e2 + (45.0 / 8.0) * e4 + (5.0 / 16.0) * e6) / ((1.0 + 3.0 * e2 + (3.0 / 8.0) * e4) * std::pow(1.0 - e2, 1.5)); // Hut 1981, Eq. (42)

    // if the star is rotating (super) synchronously AND quadratic 'e' terms cause the star to spin up further, ignore the higher order terms
    if ((utils::Compare(p_Star->Omega(), pseudo_sync_limit) > 0) && (utils::Compare((ImK22 + e2_spin_term), 0.0) > 0)){e2_spin_term = 0.0;}
    return (3.0 / 2.0) * (1.0 / MoIstar) * (G_AU_Msol_yr * massCompanion * massCompanion / R1_AU) * R1_over_a_6 * (ImK22 + e2_spin_term);
}


/*
 * Calculate the change in semi-major axis based on secular equations for tidal evolution given the tidal Love number
 * Zahn, 1977, Eq. (3.6)
 *
 *
 * double CalculateDSemiMajorAxisTidalDt(const DBL_DBL_DBL_DBL p_ImKnm, const BinaryConstituentStar* p_Star)
 *
 * @param   [IN]    p_ImKnm                     Imaginary [(1,0), (1,2), (2,2), (3,2)] components of the potential tidal Love number of star (unitless)
 * @param   [IN]    p_Star                      Star for which impact on semi-major axis is to be calculated
 * @return                                      Change in semi-major axis for binary (AU/yr)
 */    
double BaseBinaryStar::CalculateDSemiMajorAxisTidalDt(const DBL_DBL_DBL_DBL p_ImKnm, const BinaryConstituentStar* p_Star) {
    
    double massStar      = p_Star->Mass();
    double radiusStar    = p_Star->Radius();
    double massCompanion = p_Star == m_Star1 ? m_Star2->Mass() : m_Star1->Mass();
    
    double e2 = m_Eccentricity * m_Eccentricity;
    double e4 = e2 * e2;
    double e6 = e4 * e2;

    double ImK10, ImK12, ImK22, ImK32;
    std::tie(ImK10, ImK12, ImK22, ImK32) = p_ImKnm;

    double R1_AU       = radiusStar * RSOL_TO_AU;
    double R1_over_a   = R1_AU / m_SemiMajorAxis;
    double R1_over_a_7 = R1_over_a * R1_over_a * R1_over_a * R1_over_a * R1_over_a * R1_over_a * R1_over_a;
    double e2_sma_term = e2 * ((3.0 * ImK10 / 4.0) + (ImK12 / 8.0) - (5.0 * ImK22) + (147.0 * ImK32 / 8.0));

    double pseudo_sync_limit = OrbitalAngularVelocity() * (1.0 + (15.0 / 2.0) * e2 + (45.0 / 8.0) * e4 + (5.0 / 16.0) * e6) / ((1.0 + 3.0 * e2 + (3.0 / 8.0) * e4) * std::pow(1.0 - e2, 1.5)); // Hut 1981, Eq. (42)

    // if the star is rotating (super) synchronously AND quadratic 'e' terms cause the star to spin up further, ignore the higher order terms.
    // Note: here we use the SPIN e^2 terms (not the semi-major axis terms) to determine when to ignore the higher order terms in semi-major axis evolution.
    // this is to ensure that the higher order terms are always consistently applied/ignored across the tidal evolution equations.
    double e2_spin_term = e2 *  ((ImK12 / 4.0) - (5.0 * ImK22) + (49.0 * ImK32 / 4.0));
    if ((utils::Compare(p_Star->Omega(), pseudo_sync_limit) > 0) && (utils::Compare((ImK22 + e2_spin_term), 0.0) > 0)){e2_sma_term = 0.0;}

    return -(3.0 / OrbitalAngularVelocity()) * (1.0 + (massCompanion / massStar)) * (G_AU_Msol_yr * massCompanion / R1_AU / R1_AU) * R1_over_a_7 * (ImK22 + e2_sma_term);
}


/*
 * Resolves supernova event - one of the stars has gone supernova!
 *
 * Assign a random supernova kick according to the user specified options and then update the orbit and velocities.
 * Vector algebra is directly based on Pfahl, Rappaport, Podsiadlowski 2002, Appendix B:
 * https://arxiv.org/abs/astro-ph/0106141 
 * The change of reference basis angles, ThetaE, PhiE, and PsiE, are the standard Euler angles (see vector3d.h)
 *
 * Note: the systemic speed is only valid for intact binaries, and component speeds are only valid for disrupted binaries.
 * 
 * Logic:
 *  
 *     if (Unbound before SN):
 *  
 *         Must be 2nd SN, only need to update starSN component velocity (rotated into previous reference frame).
 *  
 *     else: (Intact before SN)
 *  
 *         Evolve binary according to vector algebra to determine centerofmass velocity, h', e', a', and whether bound or unbound.
 *         Update binary systemic velocity (even if disrupted, just for consistency) - rotate into previous reference frame if needed.
 *   
 *         if now unbound:
 *  
 *             Set m_Unbound to True - should be the only place in the code this is done.
 *  
 *             Continue vector algebra to find v1inf and v2inf.
 *             Add these values to previous component velocities (rotated if need be) which will be the systemic velocity if this is the 2nd SN. 
 *  
 *             For unbound binary, new Euler Angles should be randomized (see vector3d.cpp).
 *  
 *         if still intact:
 *  
 *             Binary systemic velocity has already been set, so just set the component velocities to the same vector.
 *             (this is to make it easier to add just a component velocity later).
 *  
 *             For intact binary, Euler Angles must be calculated according to the vector algebra (see vector3d.h).
 *
 *
 * void ResolveSupernova()
 *
 */
void BaseBinaryStar::ResolveSupernova() {
// Functions defined in vector3d.h
// Defined here for convenience - undefined later
#define cross(x,y)        Vector3d::Cross(x, y)
#define dot(x,y)          Vector3d::Dot(x, y) 
#define angleBetween(x,y) Vector3d::AngleBetween(x, y)
#define mag               Magnitude()
#define hat               UnitVector()
    
    // set relevant preSN parameters 
    m_EccentricityPreSN     = m_Eccentricity;                                                 
    m_SemiMajorAxisPreSN    = m_SemiMajorAxis;                                               

    double totalMassPreSN   = m_Supernova->SN_TotalMassAtCOFormation() + m_Companion->Mass();                                   // total Mass preSN
    double reducedMassPreSN = m_Supernova->SN_TotalMassAtCOFormation() * m_Companion->Mass() / totalMassPreSN;                  // reduced Mass preSN
    m_Supernova->SetOrbitalEnergyPreSN(CalculateOrbitalEnergy(reducedMassPreSN, totalMassPreSN, m_SemiMajorAxisPreSN));         // orbital energy preSN

    // define the natal kick vector (see above for precise definitions of the angles)
    double theta             = m_Supernova->SN_Theta();                                                                         // angle out of the binary plane
    double phi               = m_Supernova->SN_Phi();                                                                           // angle in the binary plane
    Vector3d natalKickVector = m_Supernova->SN_KickMagnitude() * Vector3d(cos(theta) * cos(phi), cos(theta) * sin(phi), sin(theta));
    
    // Define the rocket kick vector - will be 0 if unused. 
    // The rocket is aligned with the NS spin axis, which by default is aligned with the pre-SN orbit (0.0, 0.0, 1.0)
    // Defined here in case the system is already unbound.
    double rocketTheta        = m_Supernova->SN_RocketKickTheta();                                                              // azimuthal angle
    double rocketPhi          = m_Supernova->SN_RocketKickPhi();                                                                // polar angle
    Vector3d rocketKickVector = m_Supernova->SN_RocketKickMagnitude() * Vector3d(sin(rocketTheta) * cos(rocketPhi), sin(rocketTheta) * sin(rocketPhi), cos(rocketTheta));

    // Check if the system is already unbound
    if (IsUnbound()) {                                                                                                          // is system already unbound?
                                                                                                                                // yes
        m_Supernova->UpdateComponentVelocity( (natalKickVector+rocketKickVector).ChangeBasis(m_ThetaE, m_PhiE, m_PsiE));        // only need to update the velocity of the star undergoing SN

        m_OrbitalVelocityPreSN = 0.0;
    }
    else {                                                                                                                      // no, not unbound - evaluate orbital changes and calculate velocities
        // Evolve SN out of binary       
        
        // Pre-SN parameters
        double semiMajorAxisPrev_km     = m_SemiMajorAxis * AU_TO_KM;                                                           // semi-Major axis in km
        double eccentricityPrev         = m_Eccentricity;                                                                       // eccentricity prior to any updates to m_Eccentricity
        double sqrt1MinusEccPrevSquared = std::sqrt(1.0 - eccentricityPrev * eccentricityPrev);                                 // useful function of eccentricity

        double m1Prev                   = m_Supernova->SN_TotalMassAtCOFormation();                                             // supernova pre-SN mass (Msol)
        double m2Prev                   = m_Companion->Mass();                                                                  // companion pre-SN mass (Msol)
        double totalMassPrev            = m1Prev + m2Prev;                                                                      // total binary pre-SN mass (Msol)
        
        // Functions of eccentric anomaly
        m_Supernova->CalculateSNAnomalies(eccentricityPrev);
        double cosEccAnomaly = cos(m_Supernova->SN_EccentricAnomaly());        
        double sinEccAnomaly = sin(m_Supernova->SN_EccentricAnomaly());
        if ((utils::Compare(eccentricityPrev, 0.0) == 0) && m_Companion->IsOneOf(SN_REMNANTS)) {                                // If circular and first SN, fix eccentric anomaly to 0
            cosEccAnomaly = 1;
            sinEccAnomaly = 0;
        }

        // Derived quantities
        double aPrev   = semiMajorAxisPrev_km;
        double aPrev_2 = aPrev * aPrev;
        double aPrev_3 = aPrev_2 * aPrev;

        double omega   = std::sqrt(G_km_Msol_s * totalMassPrev / aPrev_3);                                                      // Keplerian orbital frequency (rad/s)

        Vector3d separationVectorPrev = Vector3d(aPrev * (cosEccAnomaly - eccentricityPrev), aPrev * (sinEccAnomaly) * sqrt1MinusEccPrevSquared, 0.0); // relative position vector, from m1Prev to m2Prev (km)
        double separationPrev         = separationVectorPrev.mag;                                                               // instantaneous Separation (km)
        double fact1                  = aPrev_2 * omega / separationPrev;

        Vector3d relativeVelocityVectorPrev       = Vector3d(-fact1 * sinEccAnomaly, fact1 * cosEccAnomaly * sqrt1MinusEccPrevSquared, 0.0); // relative velocity vector, in the m1Prev rest frame (km/s)
        Vector3d orbitalAngularMomentumVectorPrev = cross(separationVectorPrev, relativeVelocityVectorPrev);                    // specific orbital angular momentum vector (km^2 s^-1)
        Vector3d eccentricityVectorPrev           = cross(relativeVelocityVectorPrev, orbitalAngularMomentumVectorPrev) / 
                                                    (G_km_Msol_s * totalMassPrev) - separationVectorPrev.hat;                   // Laplace-Runge-Lenz vector (magnitude = eccentricity)

        m_OrbitalVelocityPreSN = relativeVelocityVectorPrev.mag;                                                                // pre-SN orbital velocity (km/s) 

        // Note: In the following,
        // orbitalAngularMomentumVectorPrev defines the Z-axis, 
        // eccentricityVectorPrev defines the X-axis, and
        // (orbitalAngularMomentumVectorPrev x eccentricityVectorPrev) defines the Y-axis
        
        // Apply supernova natal kick and mass loss  
        //
        // Note: the code allows for mass loss and kick in the companion 
        // (due to ablation), though we currently do not apply these.
        
        Vector3d companionRecoilVector = Vector3d(0.0, 0.0, 0.0);                                                               // km/s - The recoil of the companion due to ablation

        double m1        = m_Supernova->Mass();                                                                                 // supernova post-SN mass (Msol)
        double m2        = m_Companion->Mass();                                                                                 // companion post-SN mass (Msol)
        double totalMass = m1 + m2;                                                                                             // total binary post-SN mass (Msol)
        double fact2     = totalMassPrev * totalMass;       
        double dm1       = (m1Prev - m1);                                                                                       // mass difference of supernova (Msol)
        double dm2       = (m2Prev - m2);                                                                                       // mass difference of companion (Msol)

        Vector3d centerOfMassVelocity   = (-m2Prev * dm1 / fact2 + m1Prev * dm2 / fact2) * relativeVelocityVectorPrev + 
                                          (m1 / totalMass) * natalKickVector + (m2 / totalMass) * companionRecoilVector;        // post-SN center of mass velocity vector (km/s)

        Vector3d relativeVelocityVector = relativeVelocityVectorPrev + (natalKickVector - companionRecoilVector);               // post-SN relative velocity vector (km/s)

        Vector3d orbitalAngularMomentumVector    = cross(separationVectorPrev, relativeVelocityVector);                         // post-SN specific orbital angular momentum vector (km^2 s^-1)
        double   orbitalAngularMomentum          = orbitalAngularMomentumVector.mag;                                            // post-SN specific orbital angular momentum (km^2 s^-1)
        m_NormalizedOrbitalAngularMomentumVector = orbitalAngularMomentumVector/orbitalAngularMomentum;                         // set unit vector here to make printing out the inclination vector easier

        Vector3d eccentricityVector           = cross(relativeVelocityVector, orbitalAngularMomentumVector) / 
                                                (G_km_Msol_s * totalMass) - separationVectorPrev / separationPrev;              // post-SN Laplace-Runge-Lenz vector
        m_Eccentricity                        = eccentricityVector.mag;                                                         // post-SN eccentricity
        double eccSquared                     = m_Eccentricity * m_Eccentricity;                                                // useful function of eccentricity

        double semiMajorAxis_km               = (orbitalAngularMomentum * orbitalAngularMomentum) / (G_km_Msol_s * totalMass * (1.0 - eccSquared)); // post-SN semi-major axis (km)
        m_SemiMajorAxis                       = semiMajorAxis_km * KM_TO_AU;                                                    // post-SN semi-major axis (AU)

        // Note: similar to above,
        // orbitalAngularMomentumVector defines the Z'-axis, 
        // eccentricityVector defines the X'-axis, and
        // (orbitalAngularMomentumVector x eccentricityVector) defines the Y'-axis
         
        UpdateSystemicVelocity(centerOfMassVelocity.ChangeBasis(m_ThetaE, m_PhiE, m_PsiE));                                     // update the system velocity with the new center of mass velocity
        double reducedMass = m_Supernova->Mass() * m_Companion->Mass() / totalMass;                                             // reduced Mass
        m_Supernova->SetOrbitalEnergyPostSN(CalculateOrbitalEnergy(reducedMass, totalMass, m_SemiMajorAxis));                   // orbital energy

        // Split off and evaluate depending on whether the binary is now bound or unbound
	    if (utils::Compare(m_Eccentricity, 1.0) >= 0) {                                                                         // unbound?
                                                                                                                                // yes, unbound            
            m_Unbound = true;

            // Calculate the asymptotic Center of Mass velocity 
            double   relativeVelocityAtInfinity       = (G_km_Msol_s*totalMass/orbitalAngularMomentum) * std::sqrt(eccSquared - 1.0);
            Vector3d relativeVelocityVectorAtInfinity = relativeVelocityAtInfinity 
                                                        * (-1.0 * (eccentricityVector.hat / m_Eccentricity) 
                                                        + std::sqrt(1.0 - 1.0 / eccSquared) * cross(orbitalAngularMomentumVector.hat, eccentricityVector.hat));

            // Calculate the asymptotic velocities of Star1 (SN) and Star2 (CP)
            Vector3d component1VelocityVectorAtInfinity =  (m2 / totalMass) * relativeVelocityVectorAtInfinity + centerOfMassVelocity;
            Vector3d component2VelocityVectorAtInfinity = -(m1 / totalMass) * relativeVelocityVectorAtInfinity + centerOfMassVelocity;

            // Update the component velocities 
            m_Supernova->UpdateComponentVelocity(component1VelocityVectorAtInfinity.ChangeBasis(m_ThetaE, m_PhiE, m_PsiE));
            m_Companion->UpdateComponentVelocity(component2VelocityVectorAtInfinity.ChangeBasis(m_ThetaE, m_PhiE, m_PsiE));

            // Set Euler Angles 
            m_ThetaE = angleBetween(orbitalAngularMomentumVectorPrev, orbitalAngularMomentumVector);                            // angle between the angular momentum unit vectors, always well defined
            m_PhiE   = _2_PI * RAND->Random(); 
            m_PsiE   = _2_PI * RAND->Random(); 
        }
        else {                                                                                                                  // no - binary still bound

            // Set the component velocites to the system velocity. System velocity was already correctly set above.
             
            m_Supernova->UpdateComponentVelocity(centerOfMassVelocity.ChangeBasis(m_ThetaE, m_PhiE, m_PsiE));
            m_Companion->UpdateComponentVelocity(centerOfMassVelocity.ChangeBasis(m_ThetaE, m_PhiE, m_PsiE));

            // Calculate Euler angles - see ChangeBasis() in vector.cpp for details
            m_ThetaE = angleBetween(orbitalAngularMomentumVector, orbitalAngularMomentumVectorPrev); // angle between the angular momentum unit vectors, always well defined

            // If the new orbital A.M. is parallel or anti-parallel to the previous orbital A.M., 
            // then the cross product is not well-defined, and we need to account for degeneracy between eccentricity vectors.
            // Also, if either eccentricity is 0.0, then the eccentricity vector is not well defined.

            if ((utils::Compare(m_ThetaE, 0.0) == 0) || (utils::Compare(m_ThetaE, M_PI) == 0)) {                                // orbitalAngularMomentumVectorPrev parallel or anti-parallel to orbitalAngularMomentumVector
                if ((utils::Compare(eccentricityPrev, 0.0) == 0) || (utils::Compare(m_Eccentricity, 0.0) == 0)) {               // either e_prev or e_now is 0, so eccentricity vector is not well-defined
                    m_PhiE            = _2_PI * RAND->Random();    
                    m_PsiE            = _2_PI * RAND->Random();    
                } 
                else {                                                                                                          // both eccentricityVectorPrev and eccentricityVector well-defined
                    if (utils::Compare(m_ThetaE, 0.0) == 0){                                                                    // Orbital AM is parallel ?
                        double psiPlusPhi = angleBetween(eccentricityVector, eccentricityVectorPrev);                               // yes - then psi + phi is constant
                        m_PhiE            = _2_PI * RAND->Random();    
                        m_PsiE            = psiPlusPhi - m_PhiE;
                    }
                    else {                                      
                        double psiMinusPhi = angleBetween(eccentricityVector, eccentricityVectorPrev);                              // no - then psi - phi is constant
                        m_PhiE             = _2_PI * RAND->Random();    
                        m_PsiE             = psiMinusPhi + m_PhiE;
                    }
                }
            }
            else {                                                                                                              // neither - the cross product of the orbit normals is well-defined
                Vector3d orbitalPivotAxis = cross(orbitalAngularMomentumVectorPrev, orbitalAngularMomentumVector);              // cross product of the orbit normals

                if (utils::Compare(eccentricityPrev, 0.0) == 0 ) {                                                              // eccentricityVectorPrev well-defined?
                    m_PhiE = _2_PI * RAND->Random();                                                                            // no - set phi random
                }
                else {                                                                                                          // yes - phi is +/- angle between eccentricityVectorPrev and orbitalPivotAxis
                    m_PhiE = utils::Compare( dot(eccentricityVectorPrev, orbitalAngularMomentumVector), 0.0) >= 0               // are eccentricityVectorPrev and orbitalAngularMomentumVector in the same hemisphere?
                        ? angleBetween(eccentricityVectorPrev, orbitalPivotAxis)                                                // yes - phi in [0,pi)
                        : -angleBetween(eccentricityVectorPrev, orbitalPivotAxis);                                              // no  - phi in [-pi,0)
                }

                if ( utils::Compare(m_Eccentricity, 0.0) == 0 ) {                                                               // is eccentricityVector well-defined?
                    m_PsiE = _2_PI * RAND->Random();                                                                            // no - set psi random 
                }                                                                                              
                else {                                                                                                          // yes - psi is +/- angle between eccentricityVector and orbitalPivotAxis
                    m_PsiE = utils::Compare( dot(eccentricityVector, orbitalAngularMomentumVectorPrev), 0.0) >= 0               // are eccentricityVector and orbitalAngularMomentumVectorPrev in the same hemisphere?
                    ? angleBetween(eccentricityVector, orbitalPivotAxis)                                                        // yes - psi in [0,pi)
                    : -angleBetween(eccentricityVector, orbitalPivotAxis);                                                      // no  - psi in [-pi,0)
                }
            }

            // Note: There is some evidence for evolution of periapsis in mass transferring binaries (see e.g Dosopoulou & Kalogera 2016, 2018). 
            // This should be investigated in more depth, but until then, we assume that the periapsis *may* evolve, and accordingly randomize
            // the angle of periapsis around the new orbital angular momentum, (i.e, Psi) - RTW 15/05/20
            m_PsiE = _2_PI * RAND->Random();
        }
        
        // account for possible neutrino rocket - see Hirai+ 2024
        if (ShouldResolveNeutrinoRocketMechanism()) {

            if (IsUnbound()) {                                                                                                  // is system unbound? 
                m_Supernova->UpdateComponentVelocity(rocketKickVector.ChangeBasis(m_ThetaE, m_PhiE, m_PsiE));                   // yes - simply update the component velocity
            }
            else {                                                                                                              // no - need to update the eccentricity and system velocity
                Vector3d eccentricityVectorPreRocket             = eccentricityVector;                                          // defined earlier
                double averageOrbitalVelocityPreRocket           = std::sqrt(-2.0 * m_OrbitalEnergy/reducedMass);               // average orbital velocity post-SN (AU/yr)
                double kGrav                                     = averageOrbitalVelocityPreRocket * averageOrbitalVelocityPreRocket * reducedMass * m_SemiMajorAxis; // AU^3 * Msol / yr^2
                Vector3d totalAmVectorPreRocket                  = orbitalAngularMomentumVector * reducedMass * KM_TO_AU * KM_TO_AU * SECONDS_IN_YEAR; // Msol * AU^2 / yr (orbitalAngularMomentumVector is the specific orbital AM)
                Vector3d amVectorNormalizedByCircularAmPreRocket = totalAmVectorPreRocket * (averageOrbitalVelocityPreRocket / kGrav); // unitless!
                double theta_rotation                            = 3.0 * rocketKickVector.mag * KM_TO_AU * SECONDS_IN_YEAR / (2.0 * averageOrbitalVelocityPreRocket); // rad - need to convert velocities to same units
                    
                // apply hPlus and hMinus support vectors
                Vector3d hPlusVector  = amVectorNormalizedByCircularAmPreRocket + eccentricityVectorPreRocket;
                Vector3d hMinusVector = amVectorNormalizedByCircularAmPreRocket - eccentricityVectorPreRocket;

                // rotate hPlus and hMinus vectors so that the thrust is parallel to the z-axis, in order to apply the rotation below
                hPlusVector  = hPlusVector.RotateVectorAboutZ( -rocketPhi).RotateVectorAboutY(-rocketTheta);
                hMinusVector = hMinusVector.RotateVectorAboutZ(-rocketPhi).RotateVectorAboutY(-rocketTheta);

                // rotate vectors about the new "z-axis" - parallel to the rocket thrust
                Vector3d hPlusVector_prime  = hPlusVector.RotateVectorAboutZ(  theta_rotation);
                Vector3d hMinusVector_prime = hMinusVector.RotateVectorAboutZ(-theta_rotation);

                // rotate new hPlus and hMinus vectors back to the original frame
                hPlusVector  = hPlusVector.RotateVectorAboutY( rocketTheta).RotateVectorAboutZ(rocketPhi);
                hMinusVector = hMinusVector.RotateVectorAboutY(rocketTheta).RotateVectorAboutZ(rocketPhi);

                // calculate post-rocket values
                Vector3d normalizedAngularMomentumVectorPostRocket = 0.5 * (hPlusVector_prime + hMinusVector_prime);
                Vector3d eccentricityVectorPostRocket              = 0.5 * (hPlusVector_prime - hMinusVector_prime);

                m_NormalizedOrbitalAngularMomentumVector = normalizedAngularMomentumVectorPostRocket ;                 
                m_Eccentricity                           = eccentricityVectorPostRocket.mag;                                                        

                UpdateSystemicVelocity(rocketKickVector.ChangeBasis(m_ThetaE, m_PhiE, m_PsiE));                            
                m_Supernova->UpdateComponentVelocity(rocketKickVector.ChangeBasis(m_ThetaE, m_PhiE, m_PsiE));
                m_Companion->UpdateComponentVelocity(rocketKickVector.ChangeBasis(m_ThetaE, m_PhiE, m_PsiE));
            }
        }

        #undef hat
        #undef mag        
        #undef angleBetween
        #undef dot
        #undef cross
    }

    // Do for all systems 

    m_IPrime    = m_ThetaE;                                                                                                     // inclination angle between preSN and postSN orbital planes 
    m_CosIPrime = cos(m_IPrime);

    (void)PrintSupernovaDetails();                                                                                              // log record to supernovae logfile
    m_Supernova->ClearCurrentSNEvent();

#undef hat
#undef mag        
#undef angleBetween
#undef dot
#undef cross
}


/*
 * Determine if one or both of the stars are undergoing a supernova event,
 * and if so resolve the event(s) by calling ResolveSupernova() for each of
 * the stars as appropriate.
 *
 * void EvaluateSupernovae
 * 
 */
void BaseBinaryStar::EvaluateSupernovae() {

    m_SupernovaState = SN_STATE::NONE;                                  // not yet determined
    
    if (m_Star1->IsSNevent()) {                                         // star1 supernova
        m_SupernovaState = SN_STATE::STAR1;                             // star1

        // resolve star1 supernova
        m_Supernova = m_Star1;                                          // supernova
        m_Companion = m_Star2;                                          // companion
        ResolveSupernova();                                             // resolve supernova
    }

    if (m_Star2->IsSNevent()) {                                         // star2 supernova                                                                                                        
        m_SupernovaState = m_SupernovaState == SN_STATE::NONE           // star1 not supernova?
                            ? SN_STATE::STAR2                           // yes - just star2
                            : SN_STATE::BOTH;                           // no - both 

        // resolve star2 supernova
        m_Supernova = m_Star2;                                          // supernova
        m_Companion = m_Star1;                                          // companion
        ResolveSupernova();                                             // resolve supernova
    }
}


/*
 * Apply optional post-CE circumbinary disk evolution, following the steps below:
 *
 * 1. Disk formation. The CircumbinaryDisk module assigns a fraction of the total
 *    binary mass lost during CE and a fraction of the binary's pre-RLOF
 *    total angular momentum to the disk, then checks whether that angular
 *    momentum is large enough for the material to orbit outside the adopted
 *    inner disk radius. If not, COMPAS continues with the ordinary post-CE state.
 *
 * 2. Disk evolution. The CBD orbital evolution in response to accreted mass
 *    is calculated using spindler-c (based on Valli+2024), modified to account for Eddington-limited accretion.
 *    Mass that is not accreted due to the Eddington limit is assumed to be ejected
 *    from the vicinity of the accretor, carrying its component-specific orbital
 *    angular momentum.  The Spindler formalism assumes that the initial CBD
 *    reservoir is much smaller than the post-CE binary mass.
 *
 * A formed CBD is stored as an active reservoir. Later COMPAS timesteps
 * process it before ordinary binary event checks, and the CBD event is logged
 * when the reservoir is exhausted or the disk is truncated by another event.
 *
 * void ApplyCircumbinaryDiskAfterCommonEnvelope(const STELLAR_TYPE p_StellarType1PreCE,
 *                                                const STELLAR_TYPE p_StellarType2PreCE,
 *                                                const double       p_Mass1PreCE,
 *                                                const double       p_Mass2PreCE,
 *                                                const bool         p_EnvelopeFlag1,
 *                                                const bool         p_EnvelopeFlag2)
 *
 * @param   [IN]    p_StellarType1PreCE       Stellar type of star 1 immediately before CE
 * @param   [IN]    p_StellarType2PreCE       Stellar type of star 2 immediately before CE
 * @param   [IN]    p_Mass1PreCE              Mass of star 1 immediately before CE (Msol)
 * @param   [IN]    p_Mass2PreCE              Mass of star 2 immediately before CE (Msol)
 * @param   [IN]    p_EnvelopeFlag1           Whether star 1 had an envelope immediately before CE
 * @param   [IN]    p_EnvelopeFlag2           Whether star 2 had an envelope immediately before CE
 */
void BaseBinaryStar::ApplyCircumbinaryDiskAfterCommonEnvelope(const STELLAR_TYPE p_StellarType1PreCE,
                                                              const STELLAR_TYPE p_StellarType2PreCE,
                                                              const double       p_Mass1PreCE,
                                                              const double       p_Mass2PreCE,
                                                              const bool         p_EnvelopeFlag1,
                                                              const bool         p_EnvelopeFlag2) {

    const bool supportedChannel = CircumbinaryDisk::IsSupportedCommonEnvelopeChannel(
        p_StellarType1PreCE,
        p_StellarType2PreCE,
        p_Mass1PreCE,
        p_Mass2PreCE,
        p_EnvelopeFlag1,
        p_EnvelopeFlag2
    );

    if (!supportedChannel) {
        return;
    }

    const double diskLifetimeYears = OPTIONS->CircumbinaryDiskLifetime();
    const CircumbinaryDisk::FormationOptions formationOptions{CircumbinaryDisk::MakeFormationOptionsFromCompasOptions()};

    const double mass1PostCEMsol         = m_Star1->Mass();
    const double mass2PostCEMsol         = m_Star2->Mass();
    const double semiMajorAxisPostCERsol  = m_SemiMajorAxis * AU_TO_RSOL;
    // The formation test uses the pre-RLOF orbit as the basis for the angular-momentum
    // reservoir estimate. The post-CE separation is used only to define
    // the inner CBD radius.
    const CircumbinaryDisk::FormationInput circumbinaryDiskFormationInput{
        p_Mass1PreCE + p_Mass2PreCE,
        mass1PostCEMsol + mass2PostCEMsol,
        m_SemiMajorAxisPreRLOF * AU_TO_RSOL,
        semiMajorAxisPostCERsol,
        m_TotalAngularMomentumPreRLOF,
        formationOptions
    };

    const CircumbinaryDisk::FormationResult formationResult{CircumbinaryDisk::EvaluateFormation(circumbinaryDiskFormationInput)};
    if (!formationResult.forms) {
        return;
    }

    // The formation step defines the intended CBD reservoir. The mass actually
    // supplied can be smaller if another binary event truncates the disk.
    const double initialReservoirMassMsol = formationResult.initialReservoirMassMsol;

    m_CircumbinaryDiskDetails.formed = true;
    m_CircumbinaryDiskDetails.initialReservoirMass = initialReservoirMassMsol;
    m_CircumbinaryDiskDetails.massSupplied = 0.0;
    m_CircumbinaryDiskDetails.massRetained1 = 0.0;
    m_CircumbinaryDiskDetails.massRetained2 = 0.0;
    m_CircumbinaryDiskDetails.semiMajorAxisPre = semiMajorAxisPostCERsol;
    m_CircumbinaryDiskDetails.semiMajorAxisPost = semiMajorAxisPostCERsol;
    m_CircumbinaryDiskDetails.eccentricityPre = m_Eccentricity;
    m_CircumbinaryDiskDetails.eccentricityPost = m_Eccentricity;
    m_CircumbinaryDiskDetails.formationTime = m_Time;
    m_CircumbinaryDiskDetails.mass1AtFormation = m_Star1->Mass();
    m_CircumbinaryDiskDetails.mass2AtFormation = m_Star2->Mass();
    m_CircumbinaryDiskDetails.stellarType1AtFormation = m_Star1->StellarType();
    m_CircumbinaryDiskDetails.stellarType2AtFormation = m_Star2->StellarType();

    // Store the reservoir for evolution over subsequent COMPAS timesteps.
    // This allows stellar radii, types, and Eddington limits to change while
    // the disk is active.
    m_ActiveCircumbinaryDisk.active = true;
    m_ActiveCircumbinaryDisk.initialReservoirMass = initialReservoirMassMsol;
    m_ActiveCircumbinaryDisk.remainingReservoirMass = initialReservoirMassMsol;
    m_ActiveCircumbinaryDisk.supplyRateMsolPerYear = initialReservoirMassMsol / diskLifetimeYears;
    m_ActiveCircumbinaryDisk.remainingLifetimeYears = diskLifetimeYears;
    m_ActiveCircumbinaryDisk.massSupplied = 0.0;
    m_ActiveCircumbinaryDisk.massRetained1 = 0.0;
    m_ActiveCircumbinaryDisk.massRetained2 = 0.0;
    m_RestartTimestepAfterImmediateEvent = true;

}


/*
 * Apply a CBD-driven stellar mass change through the normal COMPAS update path
 *
 * Non-compact accretors also have their effective initial mass, age, and
 * rejuvenation state remapped after gaining mass.
 *
 * void ApplyCircumbinaryDiskMassChange(BinaryConstituentStar *p_Star,
 *                                       const double           p_FinalMass)
 *
 * @param   [IN]    p_Star                     Star whose mass is to be updated
 * @param   [IN]    p_FinalMass                Final stellar mass after CBD accretion (Msol)
 */
void BaseBinaryStar::ApplyCircumbinaryDiskMassChange(BinaryConstituentStar *p_Star, const double p_FinalMass) {

    const double deltaMass = p_FinalMass - p_Star->Mass();
    if (utils::Compare(deltaMass, 0.0) == 0) return;

    const bool remapEffectiveInitialMass = utils::Compare(deltaMass, 0.0) > 0 && !p_Star->IsOneOf(COMPACT_OBJECTS);

    (void)p_Star->UpdateAttributes(deltaMass, 0.0, false);

    if (remapEffectiveInitialMass) {
        p_Star->UpdateInitialMass();
        p_Star->UpdateAgeAfterMassLoss();
        p_Star->ApplyMassTransferRejuvenationFactor();
        p_Star->UpdateAttributes(0.0, 0.0, true);
    }
}


/*
 * FinaliseActiveCircumbinaryDisk()
 *
 * Deactivate the active finite-duration CBD and print the event record.
 *
 * The post-CBD orbital fields are deliberately not sampled here from the
 * current binary state.  They are cached immediately after each CBD increment
 * in EvolveActiveCircumbinaryDiskOneTimestep().  This distinction matters when
 * a later immediate event, such as a disruptive SN, terminates the disk: the CBD
 * row should report the last state produced by CBD evolution, not the post-SN
 * orbit.
 *
 * void FinaliseActiveCircumbinaryDisk()
 */
void BaseBinaryStar::FinaliseActiveCircumbinaryDisk() {

    const double initialReservoirMassMsol = std::max(m_ActiveCircumbinaryDisk.initialReservoirMass, 0.0);
    const double completionToleranceMsol = std::max(CBD_RESERVOIR_COMPLETION_ABSOLUTE_TOLERANCE_MSOL,
                                                CBD_RESERVOIR_COMPLETION_RELATIVE_TOLERANCE * std::max(initialReservoirMassMsol, 1.0));

    const bool completedByMass =
        utils::Compare(initialReservoirMassMsol, 0.0) > 0 &&
        utils::Compare(m_ActiveCircumbinaryDisk.remainingReservoirMass, 0.0, completionToleranceMsol) <= 0;

    const bool completedByDuration =
        utils::Compare(initialReservoirMassMsol, 0.0) > 0 &&
        utils::Compare(m_ActiveCircumbinaryDisk.supplyRateMsolPerYear, 0.0) > 0 &&
        utils::Compare(m_ActiveCircumbinaryDisk.remainingLifetimeYears, 0.0) <= 0;

    const bool completed = completedByMass || completedByDuration;

    if (completed) {
        // Under the constant-supply-rate prescription, exhausting the adopted
        // lifetime and exhausting the intended reservoir are the same physical
        // completion condition.  Clamp away numerical residuals so the logged
        // supplied mass exactly matches the initial reservoir.
        m_ActiveCircumbinaryDisk.remainingReservoirMass = 0.0;
        m_ActiveCircumbinaryDisk.remainingLifetimeYears = 0.0;
        m_ActiveCircumbinaryDisk.massSupplied = initialReservoirMassMsol;
    }

    // The live stellar masses may already have been
    // changed by the event ending the CBD.  Use the tracked CBD increments.
    m_CircumbinaryDiskDetails.massSupplied  = std::max(m_ActiveCircumbinaryDisk.massSupplied, 0.0);
    m_CircumbinaryDiskDetails.massRetained1 = m_ActiveCircumbinaryDisk.massRetained1;
    m_CircumbinaryDiskDetails.massRetained2 = m_ActiveCircumbinaryDisk.massRetained2;
    m_ActiveCircumbinaryDisk.active = false;

    (void)PrintCircumbinaryDisk();
}


/*
 * EvolveActiveCircumbinaryDiskOneTimestep()
 *
 * Apply one finite-duration CBD increment during the current COMPAS timestep.
 * This allows the stellar clock, wind mass loss, stellar radii/types, and
 * Eddington limits to update between CBD increments instead of freezing those
 * quantities for the full CBD lifetime at the CE event. The binary's orbital parameters
 * can also change due to winds and tides.
 *
 * The disk mass supplied in this call is the smaller of supplyRate * dt and the
 * remaining reservoir.  If CBD accretion triggers an AIC, the ordinary
 * post-increment supernova check in EvaluateBinary() handles it.
 *
 * void EvolveActiveCircumbinaryDiskOneTimestep(const double p_Dt)
 *
 * @param   [IN]    p_Dt                       Current COMPAS timestep (Myr)
 */
void BaseBinaryStar::EvolveActiveCircumbinaryDiskOneTimestep(const double p_Dt) {

    if (!m_ActiveCircumbinaryDisk.active) return;

    const double dtYears = std::min(p_Dt * MYR_TO_YEAR, m_ActiveCircumbinaryDisk.remainingLifetimeYears);
    const double initialReservoirMassMsol = std::max(m_ActiveCircumbinaryDisk.initialReservoirMass, 0.0);
    const double completionToleranceMsol = std::max(CBD_RESERVOIR_COMPLETION_ABSOLUTE_TOLERANCE_MSOL,
                                                CBD_RESERVOIR_COMPLETION_RELATIVE_TOLERANCE * std::max(initialReservoirMassMsol, 1.0));

    const bool reservoirExhausted = utils::Compare(m_ActiveCircumbinaryDisk.remainingReservoirMass, 0.0, completionToleranceMsol) <= 0;
    if (utils::Compare(dtYears, 0.0) <= 0 || reservoirExhausted) {
        FinaliseActiveCircumbinaryDisk();
        return;
    }

    const double suppliedMassThisStepMsol = std::min(
        m_ActiveCircumbinaryDisk.supplyRateMsolPerYear * dtYears,
        m_ActiveCircumbinaryDisk.remainingReservoirMass
    );

    if (utils::Compare(suppliedMassThisStepMsol, 0.0) <= 0) {
        FinaliseActiveCircumbinaryDisk();
        return;
    }

    const double mass1BeforeCBDMsol = m_Star1->Mass();
    const double mass2BeforeCBDMsol = m_Star2->Mass();
    const CircumbinaryDisk::EvolutionOptions evolutionOptions{CircumbinaryDisk::MakeEvolutionOptionsFromCompasOptions()};

    const CircumbinaryDisk::EvolutionInput evolutionInput{
        mass1BeforeCBDMsol,
        mass2BeforeCBDMsol,
        m_Star1->Radius(),
        m_Star2->Radius(),
        m_Star1->StellarType(),
        m_Star2->StellarType(),
        m_Eccentricity,
        suppliedMassThisStepMsol,
        dtYears,
        evolutionOptions
    };

    const CircumbinaryDisk::EvolutionTrack track{CircumbinaryDisk::EvolveTrack(evolutionInput)};

    const double finalMass1Msol = track.mass1Msol;
    const double finalMass2Msol = track.mass2Msol;

    m_ActiveCircumbinaryDisk.massRetained1 += finalMass1Msol - mass1BeforeCBDMsol;
    m_ActiveCircumbinaryDisk.massRetained2 += finalMass2Msol - mass2BeforeCBDMsol;

    m_SemiMajorAxis = m_SemiMajorAxis * track.semiMajorAxisFactor;
    m_Eccentricity  = track.eccentricity;

    ApplyCircumbinaryDiskMassChange(m_Star1, finalMass1Msol);
    ApplyCircumbinaryDiskMassChange(m_Star2, finalMass2Msol);

    m_ActiveCircumbinaryDisk.remainingLifetimeYears = std::max(m_ActiveCircumbinaryDisk.remainingLifetimeYears - dtYears, 0.0);
    m_ActiveCircumbinaryDisk.remainingReservoirMass = std::max(m_ActiveCircumbinaryDisk.remainingReservoirMass - suppliedMassThisStepMsol, 0.0);
    m_ActiveCircumbinaryDisk.massSupplied += suppliedMassThisStepMsol;

    const bool completedByMass = utils::Compare(m_ActiveCircumbinaryDisk.remainingReservoirMass, 0.0, completionToleranceMsol) <= 0;
    const bool completedByDuration = utils::Compare(m_ActiveCircumbinaryDisk.remainingLifetimeYears, 0.0) <= 0;

    // Mirror the cumulative disk increments before an interrupting event.
    m_CircumbinaryDiskDetails.massSupplied      = std::max(m_ActiveCircumbinaryDisk.massSupplied, 0.0);
    m_CircumbinaryDiskDetails.massRetained1     = m_ActiveCircumbinaryDisk.massRetained1;
    m_CircumbinaryDiskDetails.massRetained2     = m_ActiveCircumbinaryDisk.massRetained2;
    m_CircumbinaryDiskDetails.semiMajorAxisPost = m_SemiMajorAxis * AU_TO_RSOL;
    m_CircumbinaryDiskDetails.eccentricityPost  = m_Eccentricity;

    if (completedByMass || completedByDuration) {
        FinaliseActiveCircumbinaryDisk();
    }
}



/*
 * Calculate post-common-envelope eccentricity from user prescription
 *
 * double CalculatePostCommonEnvelopeEccentricity()
 *
 * @return                                      Eccentricity to assign immediately after common envelope evolution
 */
double BaseBinaryStar::CalculatePostCommonEnvelopeEccentricity() const {

    // The PRE_RLOF_CAP and PRE_RLOF_FRACTION prescriptions use the eccentricity
    // stored at first RLOF contact, before any RLOF circularisation.  See InitialiseMassTransfer().
    switch (OPTIONS->PostCommonEnvelopeEccentricityPrescription()) {
        case POST_COMMON_ENVELOPE_ECCENTRICITY_PRESCRIPTION::PRE_RLOF_CAP: {
            return std::min(m_EccentricityPreRLOF, OPTIONS->PostCommonEnvelopeEccentricityCap());
        }
        case POST_COMMON_ENVELOPE_ECCENTRICITY_PRESCRIPTION::PRE_RLOF_FRACTION: {
            return OPTIONS->PostCommonEnvelopeEccentricityFraction() * m_EccentricityPreRLOF;
        }
        case POST_COMMON_ENVELOPE_ECCENTRICITY_PRESCRIPTION::CIRCULAR: {
            return 0.0;
        }
    }

    return 0.0;
}


/*
 * Resolve a Common Envelope Event
 *
 * The binary has entered a common envelope event. This function updates the binary parameters accordingly
 *
 * From Hurley et al. 2002, section 2.7.1:
 *
 *    Common-envelope evolution occurs either as a result of a collision between
 *    a star with a dense core (k1 {2,3,4,5,6,8,9}) or at the onset of RLOF where mass
 *    is transferred from a giant (k1 {2,3,4,5,6,8,9}) on a dynamical time-scale
 *
 *
 * void ResolveCommonEnvelopeEvent()
 */
void BaseBinaryStar::ResolveCommonEnvelopeEvent() {
    
    if (m_ActiveCircumbinaryDisk.active) {
        // A new common-envelope event interrupts the finite-duration CBD.
        FinaliseActiveCircumbinaryDisk();
    }

    double alphaCE = OPTIONS->CommonEnvelopeAlpha();                                                                    // CE efficiency parameter

	double eccentricity      = Eccentricity();								                                            // current eccentricity (before CEE)
    double semiMajorAxisRsol = SemiMajorAxisRsol();                                                                     // current semi-major axis in default units, Rsol (before CEE)
    double periastronRsol    = PeriastronRsol();                                                                        // periastron, Rsol (before CEE)
    double rRLd1Rsol         = periastronRsol * CalculateRocheLobeRadius_Static(m_Star1->Mass(), m_Star2->Mass());      // Roche-lobe radius at periastron in Rsol at the moment where CEE begins, seen by star1
    double rRLd2Rsol         = periastronRsol * CalculateRocheLobeRadius_Static(m_Star2->Mass(), m_Star1->Mass());      // Roche-lobe radius at periastron in Rsol at the moment where CEE begins, seen by star2
    double omegaSpin1_pre_CE = m_Star1->Omega();                                                                        // star1 spin (before CEE)
    double omegaSpin2_pre_CE = m_Star2->Omega();                                                                        // star2 spin (before CEE)
    
    double semiMajorAxisAfterStage1 = 0.0;                                                                              // semi-major axis after stage 1 (to remain zero unless using 2-stage CE formalism)
    const STELLAR_TYPE stellarType1PreCE = m_Star1->StellarType();                                                        // state before the CE/CBD update
    const STELLAR_TYPE stellarType2PreCE = m_Star2->StellarType();
    const double mass1PreCE              = m_Star1->Mass();
    const double mass2PreCE              = m_Star2->Mass();

    // Clear stale CBD event state at the start of a fresh CE. Any active
    // disk has already been finalised at the start of this CE event.
    if (!m_ActiveCircumbinaryDisk.active) {
        m_CircumbinaryDiskDetails.formed = false;
    }
    
    bool isDonorMS = false;                                                                                             // check for main sequence donor
    if (OPTIONS->AllowMainSequenceStarToSurviveCommonEnvelope()) {                                                      // allow main sequence stars to survive CEE?
        if (m_Star1->IsOneOf(ALL_MAIN_SEQUENCE)) {                                                                      // yes - star1 MS_LTE_07, MS_GT_07, CHEMICALLY_HOMOGENEOUS or NAKED_HELIUM_STAR_MS?
            isDonorMS    = isDonorMS || m_Star1->IsRLOF();                                                              // yes - donor MS?
            m_Mass1Final = m_Star1->Mass();                                                                             // set mass
            m_MassEnv1   = 0.0;                                                                                         // no envelope
        }
        else {                                                                                                          // no, star1 not MS_LTE_07, MS_GT_07, CHEMICALLY_HOMOGENEOUS or NAKED_HELIUM_STAR_MS
            m_Mass1Final = m_Star1->CoreMass();                                                                         // set mass
            m_MassEnv1   = m_Star1->Mass() - m_Star1->CoreMass();                                                       // and envelope
        }

        if (m_Star2->IsOneOf(ALL_MAIN_SEQUENCE)) {                                                                      // star2 MS_LTE_07, MS_GT_07, CHEMICALLY_HOMOGENEOUS or NAKED_HELIUM_STAR_MS?
            isDonorMS    = isDonorMS || m_Star2->IsRLOF();                                                              // yes - donor MS?
            m_Mass2Final = m_Star2->Mass();                                                                             // yes - set mass
            m_MassEnv2   = 0.0;                                                                                         // no envelope
        }
        else {                                                                                                          // no, star2 not MS_LTE_07, MS_GT_07, CHEMICALLY_HOMOGENEOUS or NAKED_HELIUM_STAR_MS
            m_Mass2Final = m_Star2->CoreMass();                                                                         // set mass
            m_MassEnv2   = m_Star2->Mass() - m_Star2->CoreMass();                                                       // and envelope
        }
    }
    else {                                                                                                              // no don't allow main sequence stars to survive CEE; should lead to stellar merger
        m_Mass1Final = m_Star1->CoreMass();                                                                             // set mass1
        m_MassEnv1   = m_Star1->Mass() - m_Star1->CoreMass();                                                           // and envelope1
        m_Mass2Final = m_Star2->CoreMass();                                                                             // set mass2
        m_MassEnv2   = m_Star2->Mass() - m_Star2->CoreMass();                                                           // and envelope2
    }

    bool envelopeFlag1 = utils::Compare(m_MassEnv1, 0.0) > 0 && utils::Compare(m_Mass1Final, 0.0) > 0;                  // star1 not massless remnant and has envelope?
    bool envelopeFlag2 = utils::Compare(m_MassEnv2, 0.0) > 0 && utils::Compare(m_Mass2Final, 0.0) > 0;                  // star2 not massless remnant and has envelope?
    m_CEDetails.doubleCoreCE = envelopeFlag1 && envelopeFlag2;

    m_CEDetails.CEEcount++;                                                                                             // increment CEE count
    m_RLOFDetails.simultaneousRLOF = m_Star1->IsRLOF() && m_Star2->IsRLOF();                                            // check for simultaneous RLOF

    m_Star1->CalculateCommonEnvelopeValues();                                                                           // calculate common envelope values for star1
    m_Star2->CalculateCommonEnvelopeValues();                                                                           // calculate common envelope values for star2

    double lambda1 = m_Star1->LambdaAtCEE();                                                                            // measures the envelope binding energy of star 1
    double lambda2 = m_Star2->LambdaAtCEE();                                                                            // measures the envelope binding energy of star 2

    m_Star1->SetPreCEEValues();                                                                                         // squirrel away pre CEE stellar values for star 1
    m_Star2->SetPreCEEValues();                                                                                         // squirrel away pre CEE stellar values for star 2
  	SetPreCEEValues(semiMajorAxisRsol, eccentricity, rRLd1Rsol, rRLd2Rsol);                                             // squirrel away pre CEE binary values
    
    m_MassTransferTimescale = MT_TIMESCALE::CE;
    m_MassLossRateInRLOF    = DBL_MAX;
    
	// double common envelope phase prescription (Brown 1995) to calculate new semi-major axis
	// due to the CEE as described in Belczynsky et al. 2002, eq. (12)
    
    switch (OPTIONS->CommonEnvelopeFormalism()) {
        case CE_FORMALISM::ENERGY: {

            double k1         = m_Star1->IsOneOf(COMPACT_OBJECTS) ? 0.0 : (2.0 / (lambda1 * alphaCE)) * m_Star1->Mass() * m_MassEnv1 / m_Star1->Radius();
            double k2         = m_Star2->IsOneOf(COMPACT_OBJECTS) ? 0.0 : (2.0 / (lambda2 * alphaCE)) * m_Star2->Mass() * m_MassEnv2 / m_Star2->Radius();
            double k3         = m_Star1->Mass() * m_Star2->Mass() / periastronRsol;                                     // assumes immediate circularisation at periastron at start of CE
            double k4         = (m_Mass1Final * m_Mass2Final);
            double aFinalRsol = k4 / (k1 + k2 + k3);
            m_SemiMajorAxis   = aFinalRsol * RSOL_TO_AU;
        } break;

        case CE_FORMALISM::TWO_STAGE: {
            // two-stage common envelope, Hirai & Mandel (2022)
            
            double convectiveEnvelopeMass1, maxConvectiveEnvelopeMass1, endOfFirstStageMass1, mass1=m_Star1->Mass();
            std::tie(convectiveEnvelopeMass1, maxConvectiveEnvelopeMass1) = m_Star1->CalculateConvectiveEnvelopeMass();
            
            double convectiveEnvelopeMass2, maxConvectiveEnvelopeMass2, endOfFirstStageMass2, mass2=m_Star2->Mass();
            std::tie(convectiveEnvelopeMass2, maxConvectiveEnvelopeMass2) = m_Star2->CalculateConvectiveEnvelopeMass();
            
            //if the total mass > 8 Msun, the mass of the envelope participating in the first stage is the mass of the convective outer envelope (as in the current 2-stage model)
            //if mass < 2 Msun, the entire envelope participates in the first stage
            //in between, we linearly interpolate [see issue #1213]
            
            if (utils::Compare(mass1, 8.0) >= 0)
                endOfFirstStageMass1 = mass1 - convectiveEnvelopeMass1;
            else if (utils::Compare(mass1, 2.0) <= 0)
                endOfFirstStageMass1 = m_Mass1Final;
            else
                endOfFirstStageMass1 = m_Mass1Final + (m_MassEnv1 - convectiveEnvelopeMass1) * (mass1 - 2.0) / 6.0;
                
            if (utils::Compare(mass2, 8.0) >= 0)
                endOfFirstStageMass2 = mass2 - convectiveEnvelopeMass2;
            else if (utils::Compare(mass2, 2.0) <= 0)
                endOfFirstStageMass2 = m_Mass2Final;
            else
                endOfFirstStageMass2 = m_Mass2Final + (m_MassEnv2 - convectiveEnvelopeMass2) * (mass2 - 2.0) / 6.0;

            
            // stage 1: convective envelope removal on a dynamical timescale; assumes lambda = lambda_He (this still uses the Picker convective envelope mass fit to estimate lambda)
            double lambda1    = m_Star1->CalculateConvectiveEnvelopeLambdaPicker(std::tie(convectiveEnvelopeMass1, maxConvectiveEnvelopeMass1));
            double lambda2    = m_Star2->CalculateConvectiveEnvelopeLambdaPicker(std::tie(convectiveEnvelopeMass2, maxConvectiveEnvelopeMass2));
            
            double k1         = m_Star1->IsOneOf(COMPACT_OBJECTS) ? 0.0 : (2.0 / (lambda1 * alphaCE)) * m_Star1->Mass() * (mass1 - endOfFirstStageMass1) / m_Star1->Radius();
            double k2         = m_Star2->IsOneOf(COMPACT_OBJECTS) ? 0.0 : (2.0 / (lambda2 * alphaCE)) * m_Star2->Mass() * (mass2 - endOfFirstStageMass2) / m_Star2->Radius();
            double k3         = m_Star1->Mass() * m_Star2->Mass() / periastronRsol;                                     // assumes immediate circularisation at periastron at start of CE
            double k4         = endOfFirstStageMass1 * endOfFirstStageMass2;
            
            double aFinalRsol = k4 / (k1 + k2 + k3);
            m_SemiMajorAxis   = aFinalRsol * RSOL_TO_AU;
            semiMajorAxisAfterStage1 = m_SemiMajorAxis;
            
            // stage 2: radiative envelope removal on a thermal timescale; assumed to be fully non-conservative
            // transfer the radiative intershell first from the star that is initially in RLOF (i.e., initiating CE)
            // note that in the case where both stars are in RLOF (m_RLOFDetails.simultaneousRLOF), star 1 is arbitrarily first to transfer its radiative intershell
            if (m_Star1->IsRLOF()) {
                if (utils::Compare(endOfFirstStageMass1 - m_Mass1Final, 0.0) > 0) {
                    m_SemiMajorAxis = CalculateMassTransferOrbit(endOfFirstStageMass1, -(endOfFirstStageMass1 - m_Mass1Final), endOfFirstStageMass2, m_Star2->IsDegenerate(), OPTIONS->CommonEnvelopeSecondStageBeta(), true);
                }

                if (utils::Compare(endOfFirstStageMass2 - m_Mass2Final, 0.0) > 0) {
                    m_SemiMajorAxis = CalculateMassTransferOrbit(endOfFirstStageMass2, -(endOfFirstStageMass2 - m_Mass2Final), m_Mass1Final, m_Star1->IsDegenerate(), OPTIONS->CommonEnvelopeSecondStageBeta(), true);
                }
            }
                   
            else if (m_Star2->IsRLOF()) {
                if (utils::Compare(endOfFirstStageMass2 - m_Mass2Final, 0.0) > 0) {
                    m_SemiMajorAxis = CalculateMassTransferOrbit(endOfFirstStageMass2, -(endOfFirstStageMass2 - m_Mass2Final), endOfFirstStageMass1, m_Star1->IsDegenerate(), OPTIONS->CommonEnvelopeSecondStageBeta(), true);
                }

                if (utils::Compare(endOfFirstStageMass1 - m_Mass1Final, 0.0) > 0) {
                    m_SemiMajorAxis = CalculateMassTransferOrbit(endOfFirstStageMass1, -(endOfFirstStageMass1 - m_Mass1Final), m_Mass2Final, m_Star2->IsDegenerate(), OPTIONS->CommonEnvelopeSecondStageBeta(), true);
                }
            }
        } break;

        default:                                                                                                        // unknown prescription
            // the only way this can happen is if someone added a CE_FORMALISM
            // and it isn't accounted for in this code.  We should not default here, with or without a warning.
            // We are here because the user chose a prescription this code doesn't account for, and that should
            // be flagged as an error and result in termination of the evolution of the binary.
            // The correct fix for this is to add code for the missing prescription or, if the missing
            // prescription is superfluous, remove it from the option.

            THROW_ERROR(ERROR::UNKNOWN_CE_FORMALISM);                                                                   // throw error
    }
    
    m_Eccentricity      = CalculatePostCommonEnvelopeEccentricity();                                                // assign post-CE eccentricity according to user prescription
    double postCEPeriastronAU = m_SemiMajorAxis * (1.0 - m_Eccentricity);                                               // Roche lobes should be checked at periastron
    double rRLdfin1     = postCEPeriastronAU * CalculateRocheLobeRadius_Static(m_Mass1Final, m_Mass2Final);             // Roche-lobe radius in AU after CEE, seen by star1
    double rRLdfin2     = postCEPeriastronAU * CalculateRocheLobeRadius_Static(m_Mass2Final, m_Mass1Final);             // Roche-lobe radius in AU after CEE, seen by star2
    double rRLdfin1Rsol = rRLdfin1 * AU_TO_RSOL;                                                                        // Roche-lobe radius in Rsol after CEE, seen by star1
    double rRLdfin2Rsol = rRLdfin2 * AU_TO_RSOL;                                                                        // Roche-lobe radius in Rsol after CEE, seen by star2

    m_Star1->ResolveCommonEnvelopeAccretion(m_Mass1Final);                                                              // update star1's mass after CE accretion
    m_Star2->ResolveCommonEnvelopeAccretion(m_Mass2Final);                                                              // update star2's mass after CE accretion

    // update stellar type after losing its envelope. Star1, Star2 or both if double CEE.

    if (isDonorMS || (!envelopeFlag1 && !envelopeFlag2) || (m_Star1->IsRLOF() && m_Star1->IsOneOf(WHITE_DWARFS)) || (m_Star2->IsRLOF() && m_Star2->IsOneOf(WHITE_DWARFS))) {                                                              // stellar merger
        m_MassTransferTrackerHistory = MT_TRACKING::MERGER; 
        m_Flags.stellarMerger        = true;
    }
    else if ((m_Star1->DetermineEnvelopeType()==ENVELOPE::RADIATIVE && !m_Star1->IsOneOf(ALL_MAIN_SEQUENCE)) ||
             (m_Star2->DetermineEnvelopeType()==ENVELOPE::RADIATIVE && !m_Star2->IsOneOf(ALL_MAIN_SEQUENCE)) ) {        // check if we have a non-MS radiative-envelope star
        if (!OPTIONS->AllowRadiativeEnvelopeStarToSurviveCommonEnvelope() && OPTIONS->CommonEnvelopeFormalism() != CE_FORMALISM::TWO_STAGE) { // stellar merger
            m_CEDetails.optimisticCE     = true;
            m_MassTransferTrackerHistory = MT_TRACKING::MERGER;
            m_Flags.stellarMerger        = true;
        }
    }

    if (utils::Compare(m_SemiMajorAxis, 0.0) <= 0 || utils::Compare(m_Star1->CalculateRemnantRadius() + m_Star2->CalculateRemnantRadius(), m_SemiMajorAxis * AU_TO_RSOL) > 0) { // catch merger in CE here, do not update stars
        m_MassTransferTrackerHistory = MT_TRACKING::MERGER;
        m_Flags.stellarMerger = true;
    }
    
    if (!m_Flags.stellarMerger) {                                                                                       // stellar merger?
                                                                                                                        // no - continue evolution
        STELLAR_TYPE stellarType1 = m_Star1->StellarType();                                                             // star 1 stellar type before resolving envelope loss
        STELLAR_TYPE stellarType2 = m_Star2->StellarType();                                                             // star 2 stellar type before resolving envelope loss
        
        if (envelopeFlag1) {
            m_Star1->ResolveEnvelopeLossAndSwitch();                                                                    // resolve envelope loss for star1 and switch to new stellar type
            m_Star1->SetOmega(omegaSpin1_pre_CE);                                                                       // keep the rotation frequency of the core equal to the pre-envelope-loss rotation frequency
            m_MassTransferTrackerHistory = MT_TRACKING::CE_1_TO_2_SURV;
        }

        if (envelopeFlag2) {
            m_Star2->ResolveEnvelopeLossAndSwitch();                                                                    // resolve envelope loss for star1 and switch to new stellar type
            m_Star2->SetOmega(omegaSpin2_pre_CE);                                                                       // keep the rotation frequency of the core equal to the pre-envelope-loss rotation frequency
            m_MassTransferTrackerHistory = MT_TRACKING::CE_2_TO_1_SURV;
        }
        
        if (m_CEDetails.doubleCoreCE)
            m_MassTransferTrackerHistory = MT_TRACKING::CE_DOUBLE_SURV;                                                 // record history - double CEE

        m_Star1->UpdateAttributes(0.0, 0.0, true);
        m_Star2->UpdateAttributes(0.0, 0.0, true);

        if (m_Star1->StellarType() != stellarType1 || m_Star2->StellarType() != stellarType2) {                         // stellar type change?
            (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::STELLAR_TYPE_CHANGE_DURING_CEE);                  // yes - print (log) detailed output
        }

        m_Star1->SetPostCEEValues();                                                                                    // squirrel away post CEE stellar values for star 1
        m_Star2->SetPostCEEValues();                                                                                    // squirrel away post CEE stellar values for star 2
        SetPostCEEValues(m_SemiMajorAxis * AU_TO_RSOL, semiMajorAxisAfterStage1 * AU_TO_RSOL, m_Eccentricity, rRLdfin1Rsol, rRLdfin2Rsol); // squirrel away post CEE binary values (checks for post-CE RLOF, so should be done at end)

        const bool allowImmediateRLOFPostCE = OPTIONS->AllowImmediateRLOFpostCEToSurviveCommonEnvelope();
        if ((!m_RLOFDetails.immediateRLOFPostCEE || allowImmediateRLOFPostCE) && OPTIONS->CircumbinaryDisk()) {                // only evolve CBDs for CE survivors
            // The CBD framework is a post-CE process.  It is applied only after
            // the ordinary CE calculation has produced a detached survivor; if
            // the disk evolves during later timesteps, so the usual event
            // checks handle any subsequent RLOF.
            ApplyCircumbinaryDiskAfterCommonEnvelope(stellarType1PreCE, stellarType2PreCE, mass1PreCE, mass2PreCE, envelopeFlag1, envelopeFlag2);
        }

        if (m_RLOFDetails.immediateRLOFPostCEE && !allowImmediateRLOFPostCE) {
            m_MassTransferTrackerHistory = MT_TRACKING::MERGER;
            m_Flags.stellarMerger        = true;
        }

    }
    
    if (m_Flags.stellarMerger && m_ActiveCircumbinaryDisk.active) FinaliseActiveCircumbinaryDisk();

    (void)PrintCommonEnvelope();                                                                                        // print (log) common envelope details
    
}


/*
 * Resolve a main-sequence merger event
 *
 * Star1 will become the merger product; Star2 will become a massless remnant
 *
 * void ResolveMainSequenceMerger()
 *
 */
void BaseBinaryStar::ResolveMainSequenceMerger() {

    // sanity check for MS merger: do nothing if conditions for MS merger are not satisfied
    if (!(m_Star1->IsOneOf(MAIN_SEQUENCE) && m_Star2->IsOneOf(MAIN_SEQUENCE) && OPTIONS->EvolveMainSequenceMergers())) return;

    // resolve MS merger
    
    double mass1 = m_Star1->Mass();
    double mass2 = m_Star2->Mass();
    double tau1  = m_Star1->Tau();
    double tau2  = m_Star2->Tau();

    double TAMSCoreMass1 = m_Star1->TAMSCoreMass();
    double TAMSCoreMass2 = m_Star2->TAMSCoreMass();
    
    double q   = std::min(mass1 / mass2, mass2 / mass1);
    double phi = 0.3 * q / (1.0 + q) / (1.0 + q);                                               // fraction of mass lost in merger, Wang+ 2022, https://www.nature.com/articles/s41550-021-01597-5
	
    double finalMass               = (1.0 - phi) * (mass1 + mass2);
    double initialHydrogenFraction = m_Star1->InitialHydrogenAbundance();
    
    double finalHydrogenMass;
    if ((OPTIONS->MainSequenceCoreMassPrescription() == CORE_MASS_PRESCRIPTION::BRCEK) &&
        (utils::Compare(m_Star1->MZAMS(), BRCEK_LOWER_MASS_LIMIT) >= 0)                &&
        (utils::Compare(m_Star2->MZAMS(), BRCEK_LOWER_MASS_LIMIT) >= 0)) {
        
        // total hydrogen masses (from the core, envelope, and the intermediate region between the core and envelope)
        double hydrogenMass1 = m_Star1->HydrogenAbundanceCore() * m_Star1->MainSequenceCoreMass() + (m_Star1->HydrogenAbundanceCore() + m_Star1->HydrogenAbundanceSurface()) * (std::min(m_Star1->InitialMainSequenceCoreMass(), m_Star1->Mass()) - m_Star1->MainSequenceCoreMass()) / 2.0 + m_Star1->HydrogenAbundanceSurface() * std::max(m_Star1->Mass() - m_Star1->InitialMainSequenceCoreMass(), 0.0);
        double hydrogenMass2 = m_Star2->HydrogenAbundanceCore() * m_Star2->MainSequenceCoreMass() + (m_Star2->HydrogenAbundanceCore() + m_Star2->HydrogenAbundanceSurface()) * (std::min(m_Star2->InitialMainSequenceCoreMass(), m_Star2->Mass()) - m_Star2->MainSequenceCoreMass()) / 2.0 + m_Star2->HydrogenAbundanceSurface() * std::max(m_Star2->Mass() - m_Star2->InitialMainSequenceCoreMass(), 0.0);
        
        // final hydrogen mass in the merger product, assuming that the lost mass comes from the envelope of the star with higher surface hydrogen abundance
        finalHydrogenMass = hydrogenMass1 + hydrogenMass2 - (m_Star1->Mass() + m_Star2->Mass() - finalMass) * std::max(m_Star1->HydrogenAbundanceSurface(), m_Star2->HydrogenAbundanceSurface());
    }
    else finalHydrogenMass = finalMass * initialHydrogenFraction - tau1 * TAMSCoreMass1 * initialHydrogenFraction - tau2 * TAMSCoreMass2 * initialHydrogenFraction;
       
    m_SemiMajorAxis = std::numeric_limits<float>::infinity();                                   // set separation to infinity to avoid subsequent fake interactions with a massless companion (RLOF, CE, etc.)
    
    m_Star1->UpdateAfterMerger(finalMass, finalHydrogenMass);
    
    m_Star2->SwitchTo(STELLAR_TYPE::MASSLESS_REMNANT);
}


/*
 * Calculate the Roche Lobe radius given the input masses
 *
 * Eggleton 1983, eq 2
 *
 *
 * double CalculateRocheLobeRadius_Static(const double p_MassPrimary, const double p_MassSecondary)
 *
 * @param   [IN]    p_MassPrimary               Mass, in Msol, of the primary star
 * @param   [IN]    p_MassSecondary             Mass, in Msol, of the secondary star
 * @return                                      Radius of Roche Lobe in units of the semi-major axis a
 */
double BaseBinaryStar::CalculateRocheLobeRadius_Static(const double p_MassPrimary, const double p_MassSecondary) {
    double q         = p_MassPrimary / p_MassSecondary;
    double qCubeRoot = std::cbrt(q);                                                                                    // cube roots are expensive, only compute once
    return 0.49 / (0.6 + log(1.0 + qCubeRoot) / qCubeRoot / qCubeRoot);
}


/*
 * Calculate the fraction of specific angular momentum with which the non-accreted mass leaves the system
 *
 * This is gamma (as in Pols's notes) or jloss (as in Belczynski et al. 2008)
 * which is the fraction of specific angular momentum with which the non-accreted mass leaves the system.
 * Macleod_linear comes from Willcox et al. (2023)
 *
 * Calculation is based on user-specified Angular Momentum Loss prescription
 *
 *
 * double CalculateGammaAngularMomentumLoss_Static(const double p_DonorMass, const double p_AccretorMass, const bool p_IsAccretorDegenerate, const bool p_IsCommonEnvelope)
 *
 * @param   [IN]    p_DonorMass                 The mass of the donor (Msol)
 * @param   [IN]    p_AccretorMass              The mass of the accretor (Msol)
 * @param   [IN]    p_IsAccretorDegenerate      True if the accretor is a degenerate star, false otherwise (need to know up front to keep this function static)
 * @param   [IN]    p_IsCommonEnvelope          True if this function is being called while in the (second stage of a 2-stage) CE
 * @return                                      The fraction of specific angular momentum with which the non-accreted mass leaves the system
 */
double BaseBinaryStar::CalculateGammaAngularMomentumLoss_Static(const double p_DonorMass, const double p_AccretorMass, const bool p_IsAccretorDegenerate, const bool p_IsCommonEnvelope) {

	double gamma;
    MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION gammaPrescription = OPTIONS->MassTransferAngularMomentumLossPrescription();
    if (p_IsCommonEnvelope) gammaPrescription = OPTIONS->CommonEnvelopeSecondStageGammaPrescription();

	switch (gammaPrescription) {                                                                                                    // which prescription?

        case MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::JEANS                : gamma = p_AccretorMass / p_DonorMass; break;             // vicinity of the donor 

        case MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::ISOTROPIC_RE_EMISSION: gamma = p_DonorMass / p_AccretorMass; break;             // vicinity of the accretor
            
        case MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::MIN:                   gamma = std::min(p_AccretorMass / p_DonorMass, p_DonorMass / p_AccretorMass); break; // the smaller of isotropic re-emission and Jeans mode mass loss
        
        case MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::ARBITRARY            : gamma = OPTIONS->MassTransferJloss(); break;

        case MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::CIRCUMBINARY_RING: {                                                            // based on the assumption that a_ring = 2*a, Vinciguerra+, 2020 
            double sumMasses = p_DonorMass + p_AccretorMass;
            gamma            = (M_SQRT2 * sumMasses * sumMasses) / (p_DonorMass * p_AccretorMass);
            } break;
            
        case MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::MACLEOD_LINEAR : {                                                              // linear interpolation on separation between accretor and L2 point
            // Interpolate linearly in separation between a_acc and a_L2, both normalized to units of separation a
            double q        = p_AccretorMass / p_DonorMass;
            double qPlus1   = 1.0 + q;
            double aL2      = std::sqrt(M_SQRT2);                                                                                   // roughly, coincides with CIRCUMBINARY_RING def above
            double aAcc     = 1.0 / qPlus1;
            double fMacleod = p_IsAccretorDegenerate 
                                ? OPTIONS->MassTransferJlossLinearFractionDegen() 
                                : OPTIONS->MassTransferJlossLinearFractionNonDegen();
            double aGamma   = aAcc + (aL2 - aAcc) * fMacleod;
            gamma           = aGamma * aGamma * qPlus1 * qPlus1 / q;
            } break;

        case MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::KLENCKI_LINEAR : {                                                              // linear interpolation on separation between accretor and L2 point
            // Interpolate linearly in specific AM loss parameter gamma
            double q        = p_AccretorMass / p_DonorMass;
            double qPlus1   = 1.0 + q;
            double qPlus1SquaredByQ = qPlus1 * qPlus1 / q;
            double aL2      = std::sqrt(M_SQRT2);                                                                                   // roughly, coincides with CIRCUMBINARY_RING def above
            double aAcc     = 1.0 / qPlus1;
            double gammaL2  = aL2 * aL2 * qPlus1SquaredByQ;
            double gammaAcc = aAcc * aAcc * qPlus1SquaredByQ;
            double fKlencki = p_IsAccretorDegenerate 
                                ? OPTIONS->MassTransferJlossLinearFractionDegen() 
                                : OPTIONS->MassTransferJlossLinearFractionNonDegen();
            gamma = gammaAcc + (gammaL2 - gammaAcc) * fKlencki;
            } break;
        default:                                                                                                                    // unknown prescription
            // the only way this can happen is if someone added an MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION
            // and it isn't accounted for in this code.  We should not default here, with or without a warning.
            // We are here because the user chose a prescription this code doesn't account for, and that should
            // be flagged as an error and result in termination of the evolution of the binary.
            // The correct fix for this is to add code for the missing prescription or, if the missing
            // prescription is superfluous, remove it from the option.

            THROW_ERROR_STATIC(ERROR::UNKNOWN_MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION);                                               // throw error
    }
    return gamma;
}


/*
 * Calculate new semi-major axis due to angular momentum loss
 *
 * Pols et al. notes; Belczynski et al. 2008, eq 32, 33
 *
 *
 * double CalculateMassTransferOrbit (const double                 p_DonorMass, 
 *                                    const double                 p_DeltaMassDonor, 
 *                                    const double                 p_AccretorMass,
                                      const bool                   p_IsAccretorDegenerate,
 *                                    const double                 p_FractionAccreted
 *                                    const bool                   p_IsCommonEnvelope)
 *
 * @param   [IN]    p_DonorMass                 Donor mass
 * @param   [IN]    p_DeltaMassDonor            Change in donor mass
 * @param   [IN]    p_AccretorMass              Accretor mass
 * @param   [IN]    p_IsAccretorDegenerate      Flag for degenerate accretors
 * @param   [IN]    p_FractionAccreted          Mass fraction lost from donor accreted by accretor
 * @param   [IN]    p_IsCommonEnvelope          True if this function is being called while in the (second stage of a 2-stage) CE
 * @return                                      Semi-major axis
 */
double BaseBinaryStar::CalculateMassTransferOrbit(const double                 p_DonorMass,
                                                  const double                 p_DeltaMassDonor,
                                                  const double                 p_AccretorMass,
                                                  const bool                   p_IsAccretorDegenerate,
                                                  const double                 p_FractionAccreted,
                                                  const bool                   p_IsCommonEnvelope) {

    double semiMajorAxis = m_SemiMajorAxis;
    
    if (utils::Compare(p_DeltaMassDonor, 0.0) < 0) {    // mass loss from donor?

        controlled_stepper_type controlled_stepper;
        state_type x(1);
        x[0] = semiMajorAxis;

        // Use boost adaptive ODE solver for speed and accuracy
        struct ode {
            double p_MassDonor0, p_MassAccretor0, p_FractionAccreted, p_IsAccretorDegenerate, p_IsCommonEnvelope;
            ode(double massDonor0, double massAccretor0, double fractionAccreted, bool isAccretorDegenerate, bool isCommonEnvelope) : p_MassDonor0(massDonor0), p_MassAccretor0(massAccretor0), p_FractionAccreted(fractionAccreted), p_IsAccretorDegenerate(isAccretorDegenerate), p_IsCommonEnvelope(isCommonEnvelope) {}

            // x is the current state of the ODE (x[0] = semi-major axis a)
            // dxdm is the change of state wrt mass (dxdm[0] = dadm)
            // p_MassChange is the cumulative change in mass of the star(s)
            void operator()(state_type const& x, state_type& dxdm, double p_MassChange ) const {
                double massD = p_MassDonor0 + p_MassChange;
                double massA = p_MassAccretor0 - p_MassChange * p_FractionAccreted;
                double jLoss = CalculateGammaAngularMomentumLoss_Static(massD, massA, p_IsAccretorDegenerate, p_IsCommonEnvelope);
                dxdm[0]      = (-2.0 / massD) * (1.0 - (p_FractionAccreted * (massD / massA)) - ((1.0 - p_FractionAccreted) * (jLoss + 0.5) * (massD / (massA + massD)))) * x[0];
            }
        };

        integrate_adaptive(controlled_stepper, ode{ p_DonorMass, p_AccretorMass, p_FractionAccreted, p_IsAccretorDegenerate, p_IsCommonEnvelope }, x, 0.0, p_DeltaMassDonor, p_DeltaMassDonor / 1000.0);
        semiMajorAxis = x[0];
    }
    
    return semiMajorAxis;
}


/*
 * Calculate the response of the donor Roche Lobe to mass loss during mass transfer per Sluys 2013, Woods et al., 2012
 *
 * Sluys 2013, eq 60, Woods et al., 2012
 * Formula from M. Sluys notes "Binary evolution in a nutshell"
 *
 *
 * double CalculateZetaRocheLobe(const double p_jLoss, const double p_beta) const
 *
 * @param   [IN]    p_jLoss                     Specific angular momentum with which mass is lost during non-conservative mass transfer
 *                                              (Podsiadlowski et al. 1992, Beta: specific angular momentum of matter [2Pia^2/P])
 * @param   [IN]    p_beta                      Fraction of donated mass that is accreted by the accretor
 * @return                                      Roche Lobe response
 */
double BaseBinaryStar::CalculateZetaRocheLobe(const double p_jLoss, const double p_beta) const {

    double donorMass    = m_Donor->Mass();                  // donor mass
    double accretorMass = m_Accretor->Mass();               // accretor mass
    double gamma        = p_jLoss;
    double q            = donorMass / accretorMass;
    double cbrt_q       = std::cbrt(q);

    double k1 = -2.0 * (1.0 - (p_beta * q) - (1.0 - p_beta) * (gamma + 0.5) * (q / (1.0 + q)));
    double k2 = (2.0 / 3.0) - cbrt_q * (1.2 * cbrt_q + 1.0 / (1.0 + cbrt_q)) / (3.0 * (0.6 * cbrt_q * cbrt_q + log(1.0 + cbrt_q)));
    double k3 = 1.0 + (p_beta * q);

    return k1 + (k2 * k3);
}


/*
 * Calculate mass loss due to winds for each star and apply loss
 *
 * JR: todo: flesh-out this documentation
 *
 * 
 * void CalculateWindsMassLoss(double p_Dt)
 *
 * @param   [IN]    p_Dt                      Time step
 */
void BaseBinaryStar::CalculateWindsMassLoss(double p_Dt) {

    m_aMassLossDiff = 0.0;                                                                                                      // initially - no change to orbit (semi-major axis) due to winds mass loss

    // Halt mass loss due to winds if the binary is in mass transfer and set the Mdot parameters of both stars appropriately
    if (OPTIONS->UseMassTransfer() && m_MassTransfer) {
            m_Star1->SetMassLossDiff(0.0);                                                                                      // JR would prefer to avoid a Setter for aesthetic reasons
            m_Star2->SetMassLossDiff(0.0);
            m_Star1->HaltWinds();
            m_Star2->HaltWinds();
    }
    else {
        if (OPTIONS->MassLossPrescription() != MASS_LOSS_PRESCRIPTION::ZERO) {                                                  // mass loss enabled?
                                                                                                                                // yes
            double mWinds1 = m_Star1->CalculateMassLossValues(p_Dt, true);                                                      // calculate new values assuming mass loss applied
            double mWinds2 = m_Star2->CalculateMassLossValues(p_Dt, true);                                                      // calculate new values assuming mass loss applied

            double aWinds  = m_SemiMajorAxisPrev * (m_Star1->Mass() + m_Star2->Mass()) / (mWinds1 + mWinds2);                   // new semi-major axis after wind mass loss, integrated to ensure a*M conservation
            
            m_Star1->SetMassLossDiff(mWinds1 - m_Star1->Mass());                                                                // JR: todo: find a better way?
            m_Star2->SetMassLossDiff(mWinds2 - m_Star2->Mass());                                                                // JR: todo: find a better way?

            m_aMassLossDiff = aWinds - m_SemiMajorAxisPrev;                                                                     // change to orbit (semi-major axis) due to winds mass loss
        }
        else {                                                                                                                  // reset total mass loss rate to zero
            m_Star1->UpdateTotalMassLossRate(0.0);
            m_Star2->UpdateTotalMassLossRate(0.0);
        }
    }
}



/**
 * Calculate the classic ablation mass loss rate with constant efficiency
 * given as a user-specified input.
 *
 * The luminosity available for ablation is assumed to be equal to the
 * spin-down luminosity of the pulsar.
 *
 * Reference:
 * Stevens, Rees & Podsiadlowski (1992), "Neutron stars and planet-mass
 * companions."
 * https://doi.org/10.1093/mnras/254.1.19P
 *
 * @param   [IN]    p_CompanionMass             Mass of the ablated companion (Msol)
 * @param   [IN]    p_CompanionRadius           Radius of the ablated companion (Rsol)
 * @param   [IN]    p_MomentOfInertia           Moment of inertia of the neutron star (g cm^2)
 * @param   [IN]    p_NSSpinDotPeriod           Spin period derivative (s^-1)
 * @param   [IN]    p_NSSpinPeriod              Spin period of the neutron star (s)
 * @param   [IN]    p_SemiMajorAxis_rsol        Binary semi-major axis (Rsol)
 * @return                                           Ablation mass loss rate (Msol yr^-1)
 */
double BaseBinaryStar::CalculateAblationMassLossRateConstantEfficiency(
    const double p_CompanionMass,
    const double p_CompanionRadius,
    const double p_MomentOfInertia,
    const double p_NSSpinDotPeriod,
    const double p_NSSpinPeriod,
    const double p_SemiMajorAxis_rsol) const {

    // Pulsar spin-down luminosity in erg s^-1
    double LspinDown =
        4.0 * M_PI * M_PI
        * p_MomentOfInertia
        * p_NSSpinDotPeriod
        / PPOW(p_NSSpinPeriod, 3.0);

    // Convert spin-down luminosity from erg s^-1 to Lsol
    LspinDown /= LSOL;
    // Gamma-ray luminosity in Lsol
    double Lgamma =
        OPTIONS->AblationSpinDownToGammaRays()
        * LspinDown;

    double Mdot =
        OPTIONS->AblationEfficiency()
        * (p_CompanionRadius /(G_SOLAR_YEAR * p_CompanionMass))
        * Lgamma
        * PPOW(p_CompanionRadius /p_SemiMajorAxis_rsol,2.0 );

    return Mdot;
}


/**
 * Calculate the ablation mass loss rate using the Ginzburg & Quataert
 * prescription, where the efficiency is determined by the system parameters.
 *
 * Reference:
 * Ginzburg & Quataert (2020), "Black widow evolution:
 * magnetic braking by an ablated wind"
 * https://arxiv.org/pdf/2001.04475
 *
 * @param   [IN]    p_CompanionMass             Mass of the ablated companion (Msol)
 * @param   [IN]    p_CompanionRadius           Radius of the ablated companion (Rsol)
 * @param   [IN]    p_NSMomentofInertia         Moment of inertia of the neutron star (g cm^2)
 * @param   [IN]    p_NSSpinDotPeriod           Spin period derivative of the neutron star (s s^-1)
 * @param   [IN]    p_NSSpinPeriod              Spin period of the neutron star (s)
 * @param   [IN]    p_SemiMajorAxis_rsol        Binary semi-major axis (Rsol)
 * @return                                      Ablation mass loss rate (Msol yr^-1)
 */
double BaseBinaryStar::CalculateAblationMassLossRateGinzburgQuataertEfficiency(
    const double p_CompanionMass,
    const double p_CompanionRadius,
    const double p_NSMomentofInertia,
    const double p_NSSpinDotPeriod,
    const double p_NSSpinPeriod,
    const double p_SemiMajorAxis_rsol) const {

    // Pulsar spin-down luminosity in erg s^-1
    double LspinDown =
        4.0 * M_PI * M_PI
        * p_NSMomentofInertia
        * p_NSSpinDotPeriod
        / PPOW(p_NSSpinPeriod, 3.0);

    // Convert spin-down luminosity to Lsol
    LspinDown /= LSOL;

    // Gamma-ray luminosity in Lsol
    double Lgamma =
        OPTIONS->AblationSpinDownToGammaRays()
        * LspinDown;

    // Orbital angular velocity in yr^-1
    double orbitalAngularVelocity = OrbitalAngularVelocity();

    // Orbital period in hours
    double orbitalPeriod = 2.0 * M_PI / orbitalAngularVelocity;
    double orbitalPeriodHours = orbitalPeriod * SECONDS_IN_YEAR / 3600.0;

    // Ginzburg & Quataert (2020) ablation efficiency
    double eta =
        2.2E-4
        * PPOW(p_CompanionMass / 0.01, 1.0 / 9.0)
        * PPOW(orbitalPeriodHours, -2.0 / 9.0)
        * PPOW(Lgamma, 1.0 / 3.0);


    double Mdot =
        eta
        * (p_CompanionRadius / (G_SOLAR_YEAR * p_CompanionMass))
        * Lgamma
        * PPOW(p_CompanionRadius / p_SemiMajorAxis_rsol, 2.0);

    return Mdot;
}


/**
 * Calculate the change in orbital angular momentum due to ablation
 * using the Kiel & Taam prescription.
 *
 * Reference:
 * Kiel & Taam (2013), "Accretion, Ablation and Propeller Evolution
 * in Close Millisecond Pulsar Binary Systems"
 * https://arxiv.org/pdf/1308.0898
 *
 * The angular momentum loss is given by
 *
 *     Delta J_orb = -Delta M_ablation (M_comp / M_total)^2
 *                   a^2 (2 pi / P_orb) sqrt(1 - e^2)
 *
 * where Delta M_ablation is the positive amount of mass lost during
 * the timestep.
 *
 * @param   [IN]    p_DeltaMassAblation       Mass lost through ablation (Msol)
 * @param   [IN]    p_CompanionMass           Mass of the companion (Msol)
 * @param   [IN]    p_TotalMass               Total binary mass (Msol)
 * @param   [IN]    p_SemiMajorAxis           Binary semi-major axis (AU)
 * @param   [IN]    p_OrbitalPeriod           Orbital period (yr)
 * @param   [IN]    p_Eccentricity            Binary eccentricity (dimensionless)
 * @return                                    Change in orbital angular momentum (Msol AU^2 yr^-1)
 */
double BaseBinaryStar::CalculateAblationOrbitalAngularMomentumLossWind(
    const double p_DeltaMassAblation,
    const double p_CompanionMass,
    const double p_TotalMass,
    const double p_SemiMajorAxis,
    const double p_OrbitalPeriod,
    const double p_Eccentricity) const {

    double deltaJOrb =
        -p_DeltaMassAblation
        * PPOW(p_CompanionMass / p_TotalMass, 2.0)
        * PPOW(p_SemiMajorAxis, 2.0)
        * (2.0 * M_PI / p_OrbitalPeriod)
        * std::sqrt(1.0 - PPOW(p_Eccentricity, 2.0));

    return deltaJOrb;
}

/**
 * Calculate the change in orbital angular momentum due to ablation
 * using the Ginzburg & Quataert prescription.
 *
 * Reference:
 * Ginzburg & Quataert (2020), "Black widow evolution:
 * magnetic braking by an ablated wind"
 * https://arxiv.org/pdf/2001.04475
 *
 * The angular momentum loss rate is given by
 *
 *     Jdot_orb = -(32 pi^3 Mdot_abl R_c^8 B_c^4 /
 *                  (mu_0^2 P_orb))^(1/3)
 *
 * where Mdot_abl is the ablation mass-loss rate, R_c is the companion
 * radius, B_c is the companion surface magnetic field, and P_orb is
 * the orbital period.
 *
 * @param   [IN]    p_CompanionRadius          Companion radius (Rsol)
 * @param   [IN]    p_CompanionMagneticField   Companion surface magnetic field (G)
 * @param   [IN]    p_MdotAblation             Ablation mass-loss rate (Msol yr^-1)
 * @param   [IN]    p_OrbitalPeriod            Orbital period (yr)
 * @param   [IN]    p_Dt                       Timestep (Myr)
 * @return                                     Change in orbital angular momentum (Msol AU^2 yr^-1)
 */
double BaseBinaryStar::CalculateAblationOrbitalAngularMomentumLossMagnetic(
    const double p_CompanionRadius,
    const double p_CompanionMagneticField,
    const double p_MdotAblation,
    const double p_OrbitalPeriod,
    const double p_Dt) const {

    // Convert input quantities to SI units
    double companionRadiusSI =
        p_CompanionRadius * RSOL_TO_CM * CM_TO_M;
    double magneticFieldSI =
        p_CompanionMagneticField * GAUSS_TO_TESLA;
    double mdotSI =
        p_MdotAblation * MSOL_TO_KG / SECONDS_IN_YEAR;
    double orbitalPeriodSI =
        p_OrbitalPeriod * SECONDS_IN_YEAR;

    // Ginzburg & Quataert (2020)
    // Jdot in SI units: kg m^2 s^-2
    double JdotSI =
        -PPOW(
            32.0 * PPOW(M_PI, 3.0)
            * mdotSI
            * PPOW(companionRadiusSI, 8.0)
            * PPOW(magneticFieldSI, 4.0)
            / (PPOW(MU_0, 2.0)* orbitalPeriodSI),1.0 / 3.0
        );

    // Convert Jdot from SI units (kg m^2 s^-2)
    // to COMPAS units (Msol AU^2 yr^-2)
    double JdotUnitSI =
        MSOL_TO_KG
        * PPOW(AU_TO_CM * CM_TO_M, 2.0)
        / PPOW(SECONDS_IN_YEAR, 2.0);
    double JdotOrb =
        JdotSI / JdotUnitSI;

    // Convert timestep from Myr to yr and calculate
    // the change in orbital angular momentum
    double deltaJOrb =
        JdotOrb * p_Dt * MYR_TO_YEAR;

    return deltaJOrb;
}


/**
 * Calculate the mass-loss rate due to ablation of the companion
 * of a neutron star.
 *
 * @return Ablation mass-loss rate in Msol/yr
 */
double BaseBinaryStar::CalculateAblationMassLossRate() const {

    // Ablation only applies to binaries containing a neutron star
    if (!HasOneOf({ STELLAR_TYPE::NEUTRON_STAR })) return 0.0;

    // Identify the neutron star and its companion
    BinaryConstituentStar* neutronStar;
    BinaryConstituentStar* companion;

    if (m_Star1->IsOneOf({ STELLAR_TYPE::NEUTRON_STAR })) {
        neutronStar = m_Star1;
        companion = m_Star2;
    }
    else {
        neutronStar = m_Star2;
        companion = m_Star1;
    }

    // No ablation for Massless Remnants or NS-BH systems
    if (companion->IsOneOf({
        STELLAR_TYPE::MASSLESS_REMNANT,
        STELLAR_TYPE::BLACK_HOLE
    })) return 0.0;

    // Require a valid bound orbit
    if (!std::isfinite(m_SemiMajorAxis) ||
        !std::isfinite(m_Eccentricity) ||
        m_SemiMajorAxis <= 0.0 ||
        m_Eccentricity > 1.0) {
        return 0.0;
    }

    double NSSpinPeriod =
        boost::get<double>(
            neutronStar->StellarPropertyValue(
                STAR_PROPERTY::PULSAR_SPIN_PERIOD
            )
        );

    double NSSpinDotPeriod =
        boost::get<double>(
            neutronStar->StellarPropertyValue(
                STAR_PROPERTY::PULSAR_SPIN_DOWN_RATE
            )
        );

    double NSMomentOfInertia = neutronStar->CalculateMomentOfInertia() * MSOL_TO_G * RSOL_TO_CM * RSOL_TO_CM;

    double SemiMajorAxis_rsol = m_SemiMajorAxis * AU_TO_RSOL;

    // Calculate ablation mass-loss rate using the selected prescription
    switch (OPTIONS->AblationMassLossPrescription()) {

        case ABLATION_MASS_LOSS_PRESCRIPTION::NONE:
            return 0.0;

        case ABLATION_MASS_LOSS_PRESCRIPTION::CONSTANT_EFFICIENCY: {

            double mDot = CalculateAblationMassLossRateConstantEfficiency(
                companion->Mass(),
                companion->Radius(),
                NSMomentOfInertia,
                NSSpinDotPeriod,
                NSSpinPeriod,
                SemiMajorAxis_rsol
            );


            return mDot;
        }

        case ABLATION_MASS_LOSS_PRESCRIPTION::GINZBURG_QUATAERT: {

            double mDot = CalculateAblationMassLossRateGinzburgQuataertEfficiency(
                companion->Mass(),
                companion->Radius(),
                NSMomentOfInertia,
                NSSpinDotPeriod,
                NSSpinPeriod,
                SemiMajorAxis_rsol
            );


            return mDot;
        }
        default:
            // TODO: throw error for unknown ablation mass-loss prescription
            return 0.0;
    }
}
  

/**
 * Calculate and apply mass loss due to ablation of the companion
 * of a neutron star over the given timestep. Updates the companion's
 * mass-loss difference and calculates the resulting change in orbital
 * separation according to the selected angular-momentum-loss prescription.
 * mdot should always be positive, and the companion's mass-loss difference will be decreased by the amount of mass lost.
 * jdot should always be negative, and the orbital angular momentum will be decreased by the amount of angular momentum lost.
 *
 * @param   [IN]    p_Dt                    Timestep in Myr
 */
void BaseBinaryStar::CalculateAblationMassLoss(const double p_Dt) {

    // Initially - no change to orbit (semi-major axis) due to ablation mass loss
    m_aAblationMassLossDiff = 0.0;

    // Ablation only applies to binaries containing a neutron star
    if (!HasOneOf({ STELLAR_TYPE::NEUTRON_STAR })) return;

    // Identify the neutron star and its companion
    BinaryConstituentStar* neutronStar;
    BinaryConstituentStar* companion;

    if (m_Star1->IsOneOf({ STELLAR_TYPE::NEUTRON_STAR })) {
        neutronStar = m_Star1;
        companion = m_Star2;
    }
    else {
        neutronStar = m_Star2;
        companion = m_Star1;
    }

    // No ablation for Massless Remnants or NS-BH systems
    if (companion->IsOneOf({
        STELLAR_TYPE::MASSLESS_REMNANT,
        STELLAR_TYPE::BLACK_HOLE
    })) return;

    // Require a valid bound orbit
    if (!std::isfinite(m_SemiMajorAxis) ||
        !std::isfinite(m_Eccentricity) ||
        m_SemiMajorAxis <= 0.0 ||
        m_Eccentricity > 1.0) {
        return;
    }

    // Calculate ablation mass-loss rate using the selected prescription
    double mDotAblation = CalculateAblationMassLossRate();

    // Calculate mass loss over timestep
    double massLoss = std::max(
        0.0,
        mDotAblation * p_Dt * MYR_TO_YEAR
    );

    // Ensure mass loss does not exceed current companion mass; AP: might be redundant now with the ChooseTimestep condition?
    massLoss = std::min(massLoss, companion->Mass());

    // Apply ablation mass loss to companion
    companion->SetMassLossDiff(
        companion->MassLossDiff() - massLoss
    );

    // Calculate orbital angular momentum change
    double deltaJOrb = 0.0;

    double orbitalAngularVelocity = OrbitalAngularVelocity();
    double orbitalPeriod = 2.0 * M_PI / orbitalAngularVelocity;

    switch (OPTIONS->AblationAngularMomentumLossPrescription()) {
        case ABLATION_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::NONE:
            break;
        
        case ABLATION_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::WIND_JDOT:

            deltaJOrb =
                CalculateAblationOrbitalAngularMomentumLossWind(
                    massLoss,
                    companion->Mass(),
                    m_Star1->Mass() + m_Star2->Mass(),
                    m_SemiMajorAxis,
                    orbitalPeriod,
                    m_Eccentricity
                );
            break;

        case ABLATION_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::MAGNETIC_JDOT:

            deltaJOrb =
                CalculateAblationOrbitalAngularMomentumLossMagnetic(
                    companion->Radius(),
                    OPTIONS->AblationCompanionMagneticField(),
                    mDotAblation,
                    orbitalPeriod,
                    p_Dt
                );
            break;

        default:
            // TODO: throw error for unknown ablation angular momentum loss prescription
            break;
    }

    // Calculate old orbital angular momentum
    double JOrbOld =
        CalculateOrbitalAngularMomentum(
            m_Star1->Mass(),
            m_Star2->Mass(),
            m_SemiMajorAxis,
            m_Eccentricity
        );

    // Apply angular momentum change
    double JOrbNew = JOrbOld + deltaJOrb;

    // Calculate new stellar masses after ablation
    double m1New = m_Star1->Mass();
    double m2New = m_Star2->Mass();

    if (companion == m_Star1) {
        m1New -= massLoss;
    }
    else {
        m2New -= massLoss;
    }

    double totalMassNew = m1New + m2New;

    // Calculate new semi-major axis from the new orbital angular momentum
    double aNew =
        PPOW(JOrbNew, 2.0) /
        (G_AU_Msol_yr * totalMassNew *
         (1.0 - PPOW(m_Eccentricity, 2.0))) *
        PPOW(totalMassNew / (m1New * m2New), 2.0);

    // Store change in semi-major axis
    m_aAblationMassLossDiff = aNew - m_SemiMajorAxis;



}



/*
 *  Check if mass transfer should happen (either star, but not both, overflowing Roche Lobe)
 *  Perform mass transfer if required and update individual stars accordingly
 *
 *  Updates class member variables
 * 
 *
 * void CalculateMassTransfer(const double p_Dt)
 *
 * @param   [IN]    p_Dt                        timestep in Myr
 */
void BaseBinaryStar::CalculateMassTransfer(const double p_Dt) {
    
    InitialiseMassTransfer();                                                                                                   // initialise - even if not using mass transfer (sets some flags we might need)
    
    if (Unbound()) return;                                                                                                      // do nothing for unbound binaries
    
    if (!OPTIONS->UseMassTransfer()) return;                                                                                    // mass transfer not enabled - nothing to do
    
    if (!m_Star1->IsRLOF() && !m_Star2->IsRLOF()) return;                                                                       // neither star is overflowing its Roche Lobe - no mass transfer - nothing to do
    
    if (OPTIONS->CHEMode() != CHE_MODE::NONE && HasTwoOf({STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS}) && HasStarsTouching()) {       // CHE enabled and both stars CH?
        m_Flags.stellarMerger = true;
        return;
    }
    
    if (HasOneOf({STELLAR_TYPE::MASSLESS_REMNANT})) return;                                                                     // one of the stars is already a massless remnant, nothing to do
    
    if (m_Star1->IsRLOF() && m_Star2->IsRLOF()) {                                                                               // both stars overflowing their Roche Lobe?
        m_CEDetails.CEEnow = true;                                                                                              // yes - common envelope event - no mass transfer
        return;                                                                                                                 // and return - nothing (else) to do
    }
    
    // one, and only one, star is overflowing its Roche Lobe - resolve mass transfer
    m_Donor    = m_Star2->IsRLOF() ? m_Star2 : m_Star1;                                                                         // donor is primary unless secondary is overflowing its Roche Lobe
    m_Accretor = m_Star2->IsRLOF() ? m_Star1 : m_Star2;                                                                         // accretor is secondary unless secondary is overflowing its Roche Lobe
    
    m_Donor->UpdateMassTransferDonorHistory();                                                                                  // add event to MT history of the donor
    
    // Calculate accretion fraction if stable
    // This passes the accretor's Roche lobe radius to m_Accretor->CalculateThermalMassAcceptanceRate()
    // just in case MT_THERMALLY_LIMITED_VARIATION::RADIUS_TO_ROCHELOBE is used; otherwise, the radius input is ignored
    double accretorRLradius = CalculateRocheLobeRadius_Static(m_Accretor->Mass(), m_Donor->Mass()) * AU_TO_RSOL * m_SemiMajorAxis * (1.0 - m_Eccentricity);
    bool donorIsHeRich      = m_Donor->IsOneOf(He_RICH_TYPES);
    
    double jLoss = m_JLoss;                                                                                                     // specific angular momentum with which mass is lost during non-conservative mass transfer, current timestep
    if (OPTIONS->MassTransferAngularMomentumLossPrescription() != MT_ANGULAR_MOMENTUM_LOSS_PRESCRIPTION::ARBITRARY) {           // arbitrary angular momentum loss prescription?
        jLoss = CalculateGammaAngularMomentumLoss();                                                                            // no - re-calculate angular momentum
    }
    
    m_MassTransferTimescale         = MT_TIMESCALE::NONE;                                                                       // initial reset

    double donorMassLossRateThermal = m_Donor->CalculateThermalMassLossRate();
 
    std::tie(std::ignore, m_FractionAccreted) = m_Accretor->CalculateMassAcceptanceRate(donorMassLossRateThermal,
                                                                                        m_Accretor->CalculateThermalMassAcceptanceRate(accretorRLradius), donorIsHeRich);
    double massDiffDonor            = MassLossToFitInsideRocheLobe(this, m_Donor, m_Accretor, m_FractionAccreted, 0.0);         // use root solver to determine how much mass should be lost from the donor to allow it to fit within the Roche lobe, fixed beta
    double betaThermal              = m_FractionAccreted;                                                                       // may need these later if the mass transfer proceeds on a thermal timescale, so we store them to avoid recomputing
    double massDiffDonorThermal     = massDiffDonor;
            
    // can the mass transfer happen on a nuclear timescale?
    if (m_Donor->IsOneOf(NON_COMPACT_OBJECTS)) {
        // if MT_ACCRETION_EFFICIENCY_PRESCRIPTION::FIXED_FRACTION, then CalculateMassAcceptanceRate() already computed the correct m_FractionAccreted and massDiffDonor (no difference between nuclear and thermal timescale MT)
        if (OPTIONS->MassTransferAccretionEfficiencyPrescription() == MT_ACCRETION_EFFICIENCY_PRESCRIPTION::THERMALLY_LIMITED || OPTIONS->MassTransferAccretionEfficiencyPrescription() == MT_ACCRETION_EFFICIENCY_PRESCRIPTION::HAMSTARS) {
            // technically, we do not know how much mass the accretor should gain until we do the calculation,
            // which impacts the RL size, so we will check whether a nuclear timescale MT was feasible later
            massDiffDonor = MassLossToFitInsideRocheLobe(this, m_Donor, m_Accretor, -1.0, m_Dt);            // use root solver to determine how much mass should be lost from the donor to allow it to fit within the Roche lobe, estimating accretion efficiency based on a mass donation rate of massDiffDonor/m_Dt for self-consistency
            std::tie(std::ignore, m_FractionAccreted) = m_Accretor->CalculateMassAcceptanceRate(massDiffDonor/m_Dt,
                                                                                                m_Accretor->CalculateThermalMassAcceptanceRate(accretorRLradius), donorIsHeRich);
        }
        
        // check that the star really would have consistently fit into the Roche lobe
        double zetaEquilibrium = m_Donor->CalculateZetaEquilibrium();
        double zetaLobe        = CalculateZetaRocheLobe(jLoss, m_FractionAccreted);
        if (utils::Compare(zetaEquilibrium, zetaLobe) > 0  && massDiffDonor > 0.0) {                                            // yes, it's nuclear timescale mass transfer; no need for utils::Compare here
            m_MassLossRateInRLOF    = massDiffDonor / m_Dt;
            m_MassTransferTimescale = MT_TIMESCALE::NUCLEAR;
            m_ZetaStar              = zetaEquilibrium;
            m_ZetaLobe              = zetaLobe;
        }
    }
    if (m_MassTransferTimescale != MT_TIMESCALE::NUCLEAR) {                                                                     // thermal timescale mass transfer (we will check for dynamically unstable / CE mass transfer later)
        m_FractionAccreted      = betaThermal;                                                                                  // m_FractionAccreted and massDiffDonor already computed for the thermal mass transfer case
        massDiffDonor           = massDiffDonorThermal;
        m_ZetaLobe              = CalculateZetaRocheLobe(jLoss, m_FractionAccreted);
        m_ZetaStar              = m_Donor->CalculateZetaAdiabatic();
        m_MassLossRateInRLOF    = donorMassLossRateThermal;
        m_MassTransferTimescale = MT_TIMESCALE::THERMAL;
    }
        
    double aInitial = m_SemiMajorAxis;                                                                                          // semi-major axis in default units, AU, current timestep
    double aFinal;                                                                                                              // semi-major axis in default units, AU, after next timestep

    // Calculate conditions for automatic (in)stability for case BB
    bool caseBBAlwaysStable           = OPTIONS->CaseBBStabilityPrescription() == CASE_BB_STABILITY_PRESCRIPTION::ALWAYS_STABLE;
    bool caseBBAlwaysUnstable         = OPTIONS->CaseBBStabilityPrescription() == CASE_BB_STABILITY_PRESCRIPTION::ALWAYS_UNSTABLE;
    bool caseBBAlwaysStableOntoNSBH   = OPTIONS->CaseBBStabilityPrescription() == CASE_BB_STABILITY_PRESCRIPTION::ALWAYS_STABLE_ONTO_NSBH;
    bool donorIsHeHGorHeGB            = m_Donor->IsOneOf({ STELLAR_TYPE::NAKED_HELIUM_STAR_HERTZSPRUNG_GAP, STELLAR_TYPE::NAKED_HELIUM_STAR_GIANT_BRANCH });
    bool accretorIsNSorBH             = m_Accretor->IsOneOf({ STELLAR_TYPE::NEUTRON_STAR, STELLAR_TYPE::BLACK_HOLE });
    bool accretorIsWD                 = m_Accretor->IsOneOf(WHITE_DWARFS); 

    // Determine stability
    bool isUnstable = false;
    if (donorIsHeHGorHeGB && (caseBBAlwaysStable || caseBBAlwaysUnstable || (caseBBAlwaysStableOntoNSBH && !accretorIsNSorBH))) { // determine stability based on case BB
        isUnstable = (caseBBAlwaysUnstable || (caseBBAlwaysStableOntoNSBH && !accretorIsNSorBH));                               // already established that donor is HeHG or HeGB - need to check if new case BB prescriptions are added
    }
    else if (accretorIsWD && (m_Accretor->WhiteDwarfAccretionRegime() == ACCRETION_REGIME::HELIUM_WHITE_DWARF_HYDROGEN_ACCUMULATION)) { 
        isUnstable = true;
        if (!m_Donor->IsOneOf(GIANTS)) m_Flags.stellarMerger = true;
    }
    else if (OPTIONS->QCritPrescription() != QCRIT_PRESCRIPTION::NONE) {                                                        // determine stability based on critical mass ratios
        // NOTE: Critical mass ratio is defined as mAccretor/mDonor
        double qCrit = m_Donor->CalculateCriticalMassRatio(m_Accretor->IsDegenerate(), m_FractionAccreted);
        isUnstable   = utils::Compare((m_Accretor->Mass() / m_Donor->Mass()), qCrit) < 0;
    }
    else {                                                                                                                      // determine stability based on zetas
        isUnstable   = (utils::Compare(m_ZetaStar, m_ZetaLobe) < 0);
    }

    // Evaluate separately for stable / unstable MT
    if (isUnstable) {                                                                                                           // unstable Mass Transfer
         m_CEDetails.CEEnow = true;
    }
    else {                                                                                                                      // stable MT
            
        double envMassDonor    = m_Donor->Mass() - m_Donor->CoreMass();
        bool isEnvelopeRemoved = false;

        if (utils::Compare(m_Donor->CoreMass(), 0.0) > 0 && utils::Compare(envMassDonor, 0.0) > 0) {                            // donor has a core and an envelope
            if (m_MassTransferTimescale == MT_TIMESCALE::THERMAL && OPTIONS->ExpelConvectiveEnvelopeAboveLuminosityThreshold() && m_Donor->DetermineEnvelopeType() == ENVELOPE::CONVECTIVE) {
                // check if pulsations remove envelope in the middle of mass transfer; if so, only remove envelope up to that point during mass transfer, leave pulsation itself to next time step
                double massPulsation    = m_Donor->Luminosity() / PPOW(10.0, OPTIONS->LuminosityToMassThreshold());     // mass at which the pulsation threshold would be passed, log_10 (L/M) = LuminosityToMassThreshold, assumes unchanged L
                if(massPulsation > m_Donor->CoreMass()) {
                    massDiffDonor = massPulsation - m_Donor->Mass();
                    isEnvelopeRemoved = false;
                }
            }
            else if (m_MassTransferTimescale == MT_TIMESCALE::THERMAL || utils::Compare (massDiffDonor, envMassDonor) >= 0) {
                // remove entire envelope if thermal timescale MT from a giant or if the amount of necessary mass loss exceeds the envelope mass
                massDiffDonor     = -envMassDonor;
                isEnvelopeRemoved = true;
            }
            else
                massDiffDonor = -massDiffDonor;                                                                                 // set mass difference if only part of enevelope removed
        }
        else {                                                                                                                  // donor has no envelope
            if (massDiffDonor <= 0.0) {                                                                                         // no root found
                // if donor cannot lose mass to fit inside Roche lobe, the only viable action is to enter CE phase -- but this probably should not happen...
                SHOW_WARN(ERROR::UNEXPECTED_ROOT_FINDER_FAILURE);
                m_CEDetails.CEEnow = true;                                                                                      // flag CE
            }
            else {                                                                                                              // have required mass loss
                massDiffDonor = -massDiffDonor;                                                                                 // set mass difference
                m_Donor->UpdateTotalMassLossRate(massDiffDonor / (p_Dt * MYR_TO_YEAR));                                         // update mass loss rate for MS donor
                m_Donor->UpdateMainSequenceCoreMass(p_Dt, massDiffDonor / (p_Dt * MYR_TO_YEAR));                                // update core mass for MS donor
            }
        }

        if (!m_CEDetails.CEEnow) {                                                                                              // CE flagged?
                                                                                                                                // no
            m_MassTransferTrackerHistory = m_Donor == m_Star1 ? MT_TRACKING::STABLE_1_TO_2_SURV : MT_TRACKING::STABLE_2_TO_1_SURV; // record what happened - for later printing

            if (m_ActiveCircumbinaryDisk.active && m_MassTransferTimescale == MT_TIMESCALE::THERMAL) {
                // The CBD prescription is not coupled to the large discrete
                // binary transformation represented by thermal-timescale stable
                // MT.  Nuclear-timescale stable MT may continue alongside the
                // active CBD.
                FinaliseActiveCircumbinaryDisk();
            }

            double massGainAccretor  = -massDiffDonor * m_FractionAccreted;                                                     // set accretor mass gain to mass loss * conservativeness
            double omegaDonor_pre_MT = m_Donor->Omega();                                                                        // used if full donor envelope is removed

            m_Accretor->UpdateTotalMassLossRate(massGainAccretor / (p_Dt * MYR_TO_YEAR));                                       // update mass gain rate for MS accretor
            m_Accretor->UpdateMainSequenceCoreMass(p_Dt, massGainAccretor / (p_Dt * MYR_TO_YEAR));                              // update core mass for MS accretor

            m_Donor->SetMassTransferDiffAndResolveWDShellChange(massDiffDonor);                                                 // set new mass of donor
            m_Accretor->SetMassTransferDiffAndResolveWDShellChange(massGainAccretor);                                           // set new mass of accretor

            aFinal              = CalculateMassTransferOrbit(m_Donor->Mass(), massDiffDonor, *m_Accretor, m_FractionAccreted, false);  // calculate new orbit
            m_aMassTransferDiff = aFinal - aInitial;                                                                            // set change in orbit (semi-major axis)
                                                                                                                    
            STELLAR_TYPE stellarTypeDonor = m_Donor->StellarType();                                                             // donor stellar type before resolving envelope loss
            
            if (isEnvelopeRemoved) {                                                                                            // if this was an envelope stripping episode, resolve envelope loss
                m_Donor->ResolveEnvelopeLossAndSwitch();                                                                        // resolve envelope loss for the donor and switch to new stellar type
                m_Donor->SetOmega(omegaDonor_pre_MT);                                                                           // keep the rotation frequency of the core equal to the pre-envelope-loss rotation frequency
            }
            
            if (m_Donor->StellarType() != stellarTypeDonor) {                                                                   // stellar type change?
                (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::STELLAR_TYPE_CHANGE_DURING_MT);                       // yes - print (log) detailed output
            }
        
            // Check if this was stable mass transfer after a CEE
            if (m_CEDetails.CEEcount > 0 && !m_RLOFDetails.stableRLOFPostCEE) {
                m_RLOFDetails.stableRLOFPostCEE = m_MassTransferTrackerHistory == MT_TRACKING::STABLE_2_TO_1_SURV ||
                                                  m_MassTransferTrackerHistory == MT_TRACKING::STABLE_1_TO_2_SURV;
            }
        }
    }
    
    // Check for recycled pulsars. Not considering CEE as a way of recycling NSs.
    if (!m_CEDetails.CEEnow && m_Accretor->IsOneOf({ STELLAR_TYPE::NEUTRON_STAR })) {                                           // accretor is a neutron star, system is not in CE 
        m_Accretor->SetRecycledNS();                                                                                            // accretor is (was) a recycled NS
    }
    else if (m_CEDetails.CEEnow && m_Accretor->IsOneOf({ STELLAR_TYPE::NEUTRON_STAR })
             && OPTIONS->NeutronStarAccretionInCE() != NS_ACCRETION_IN_CE::ZERO) {                                              // accretor is a neutron star, system is in CE
        m_Accretor->SetRecycledNS();                                                                                            // accretor is (was) a recycled NS
    }
}


/*
 * Root solver to determine how much mass needs to be lost from a donor without an envelope
 * in order to fit inside the Roche lobe
 *
 * Uses boost::math::tools::bracket_and_solve_root()
 *
 *
 * double MassLossToFitInsideRocheLobe(BaseBinaryStar *p_Binary, BinaryConstituentStar *p_Donor, BinaryConstituentStar *p_Accretor, double p_FractionAccreted, double p_MaximumAccretedMass)
 *
 * @param   [IN]    p_Binary                    (Pointer to) The binary star under examination
 * @param   [IN]    p_Donor                     (Pointer to) The star donating mass
 * @param   [IN]    p_Accretor                  (Pointer to) The star accreting mass
 * @param   [IN]    p_FractionAccreted          The fraction of the donated mass accreted by the accretor (for thermal timescale accretion)
 * @param   [IN]    p_MaximumAccretedMass       The total amount of mass that can be accreted (for nuclear timescale accretion, p_FractionAccreted should be negative for this to be used)
 * @return                                      Root found: will be -1.0 if no acceptable real root found
 */
double BaseBinaryStar::MassLossToFitInsideRocheLobe(BaseBinaryStar *p_Binary, BinaryConstituentStar *p_Donor, BinaryConstituentStar *p_Accretor, double p_FractionAccreted, double p_MaximumAccretedMass) {
    
    const boost::uintmax_t maxit = ADAPTIVE_RLOF_MAX_ITERATIONS;                                        // Limit to maximum iterations.
    boost::uintmax_t it          = maxit;                                                               // Initially our chosen max iterations, but updated with actual.

    // find root
    // we use an iterative algorithm to find the root here:
    //    - if the root finder throws an exception, we stop and return a negative value for the root (indicating no root found)
    //    - if the root finder reaches the maximum number of (internal) iterations, we stop and return a negative value for the root (indicating no root found)
    //    - if the root finder returns a solution, we check that func(solution) = 0.0 +/ ROOT_ABS_TOLERANCE
    //       - if the solution is acceptable, we stop and return the solution
    //       - if the solution is not acceptable, we reduce the search step size and try again
    //       - if we reach the maximum number of search step reduction iterations, or the search step factor reduces to 1.0 (so search step size = 0.0),
    //         we stop and return a negative value for the root (indicating no root found)
   
    double guess      = ADAPTIVE_RLOF_FRACTION_DONOR_GUESS * p_Donor->Mass();                           // Rough guess at solution

    double factorFrac = ADAPTIVE_RLOF_SEARCH_FACTOR_FRAC;                                               // search step size factor fractional part
    double factor     = 1.0 + factorFrac;                                                               // factor to determine search step size (size = guess * factor)
    
    std::pair<double, double> root(-1.0, -1.0);                                                         // initialise root - default return
    std::size_t tries = 0;                                                                              // number of tries
    bool done         = false;                                                                          // finished (found root or exceed maximum tries)?
    ERROR error       = ERROR::NONE;
    RadiusEqualsRocheLobeFunctor<double> func = RadiusEqualsRocheLobeFunctor<double>(p_Binary, p_Donor, p_Accretor, p_FractionAccreted, p_MaximumAccretedMass, &error);
    while (!done) {                                                                                     // while no error and acceptable root found

        bool isRising = true;                                                                           //guess for direction of search
        // while the change in the functor at guess may be more appropriate -- something like
        // isRising = (RLRadiusGuess-radiusAfterMassLoss) > (RLRadius - radius)? true : false;
        // or isRising = func((const double)guess) >= func((const double)guess * factor) ? false : true;
        // -- this choice is more robust given that we will be taking smaller steps anyway (following factor reduction)
        // if a bigger step does not find a solution

        // run the root finder
        // regardless of any exceptions or errors, display any problems as a warning, then
        // check if the root returned is within tolerance - so even if the root finder
        // bumped up against the maximum iterations, or couldn't bracket the root, use
        // whatever value it ended with and check if it's good enough for us - not finding
        // an acceptable root should be the exception rather than the rule, so this strategy
        // shouldn't cause undue performance issues.
        try {
            error = ERROR::NONE;
            root  = boost::math::tools::bracket_and_solve_root(func, guess, factor, isRising, utils::BracketTolerance, it); // find root
            // root finder returned without raising an exception
            if (error != ERROR::NONE) { SHOW_WARN(error); }                                             // root finder encountered an error
            else if (it >= maxit) { SHOW_WARN(ERROR::TOO_MANY_RLOF_ITERATIONS); }                       // too many root finder iterations
        }
        catch(std::exception& e) {                                                                      // catch generic boost root finding error
            // root finder exception
            // could be too many iterations, or unable to bracket root - it may not
            // be a hard error - so no matter what the reason is that we are here,
            // we'll just emit a warning and keep trying
            if (it >= maxit) { SHOW_WARN(ERROR::TOO_MANY_RLOF_ITERATIONS); }                            // too many root finder iterations
            else             { SHOW_WARN(ERROR::ROOT_FINDER_FAILED, e.what()); }                        // some other problem - show it as a warning
        }

        // we have a solution from the root finder - it may not be an acceptable solution
        // so we check if it is within our preferred tolerance
        if (fabs(func(root.first + (root.second - root.first) / 2.0)) <= ROOT_ABS_TOLERANCE) {          // solution within tolerance?
            done = true;                                                                                // yes - we're done
        }
        else if (fabs(func(root.first)) <= ROOT_ABS_TOLERANCE) {                                        // solution within tolerance at endpoint 1?
            root.second=root.first;
            done = true;                                                                                // yes - we're done
        }
        else if (fabs(func(root.second)) <= ROOT_ABS_TOLERANCE) {                                       // solution within tolerance at endpoint 2?
            root.first=root.second;
            done = true;                                                                                // yes - we're done
        }
        else {                                                                                          // no - try again
            // we don't have an acceptable solution - reduce search step size and try again
            factorFrac /= 2.0;                                                                          // reduce fractional part of factor
            factor      = 1.0 + factorFrac;                                                             // new search step size
            tries++;                                                                                    // increment number of tries
            if (tries > ADAPTIVE_RLOF_MAX_TRIES || fabs(factor - 1.0) <= ROOT_ABS_TOLERANCE) {          // too many tries, or step size 0.0?
                // we've tried as much as we can - fail here with -ve return value
                root.first  = -1.0;                                                                     // yes - set error return
                root.second = -1.0;
                SHOW_WARN(ERROR::TOO_MANY_RLOF_TRIES);                                                  // show warning
                done = true;                                                                            // we're done
            }
        }
    }
    
    return root.first + (root.second - root.first) / 2.0;                                               // Midway between brackets is our result, if necessary we could return the result as an interval here.
}


/*
 * Setup parameters for mass transfer/common envelope event
 *
 *
 * void InitialiseMassTransfer()
 */
void BaseBinaryStar::InitialiseMassTransfer() {

	m_MassTransferTrackerHistory = MT_TRACKING::NO_MASS_TRANSFER;	                                                            // Initiating flag, every timestep, to NO_MASS_TRANSFER. If it undergoes to MT or CEE, it should change.
    
    m_MassTransferTimescale      = MT_TIMESCALE::NONE;
    m_MassLossRateInRLOF         = 0.0;

    // Store the binary state before this call can circularise the orbit, so
    // post-CE eccentricity prescriptions can reference the pre-RLOF state.
    const bool   wasRLOF                    = m_RLOFDetails.isRLOF;
    const double eccentricityAtRLOFCheck    = m_Eccentricity;
    const double semiMajorAxisAtRLOFCheck   = m_SemiMajorAxis;
    const double angularMomentumAtRLOFCheck = CalculateAngularMomentum();

    m_Star1->InitialiseMassTransfer(m_CEDetails.CEEnow, m_SemiMajorAxis, m_Eccentricity);                                       // initialise mass transfer for star1
    m_Star2->InitialiseMassTransfer(m_CEDetails.CEEnow, m_SemiMajorAxis, m_Eccentricity);                                       // initialise mass transfer for star2
    
    const bool isRLOF = m_Star1->IsRLOF() || m_Star2->IsRLOF();

    if (isRLOF && !wasRLOF) {
        m_EccentricityPreRLOF          = eccentricityAtRLOFCheck;                                                                // store eccentricity before any RLOF circularisation
        m_SemiMajorAxisPreRLOF         = semiMajorAxisAtRLOFCheck;                                                               // store semi-major axis before any RLOF circularisation
        m_TotalAngularMomentumPreRLOF  = angularMomentumAtRLOFCheck;
    }

    m_RLOFDetails.isRLOF = isRLOF;

    if (isRLOF) {                                                                                                                // either star overflowing its Roche Lobe?
                                                                                                                                // yes - mass transfer if not both CH
        if (OPTIONS->CHEMode() != CHE_MODE::NONE && HasTwoOf({STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS})) {                         // CHE enabled and both stars CH?
                                                                                                                                // yes
            // equilibrate masses and circularise (check for merger is done later)

            if (utils::Compare(m_Star1->Mass(), m_Star2->Mass()) != 0) {                                                        // masses already equal?
                                                                                                                                // no - make them equal
                STELLAR_TYPE stellarType1 = m_Star1->StellarType();                                                             // star 1 stellar type before updating attributes
                STELLAR_TYPE stellarType2 = m_Star2->StellarType();                                                             // star 2 stellar type before updating attributes

                double mass = (m_Star1->Mass() + m_Star2->Mass()) / 2.0;                                                        // share mass equally
                if ((m_Star1->UpdateAttributes(mass - m_Star1->Mass(), mass - m_Star1->Mass0(), true) != stellarType1) ||       // set new mass, mass0 for star 1
                    (m_Star2->UpdateAttributes(mass - m_Star2->Mass(), mass - m_Star2->Mass0(), true) != stellarType2)) {       // set new mass, mass0 for star 2
                    (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::STELLAR_TYPE_CHANGE_DURING_CHE_EQUILIBRATION);    // print (log) detailed output if stellar type changed
                }
                m_Flags.massesEquilibrated = true;                                                                              // record that we've equilbrated
            }

            // circularise if not already
            if (utils::Compare(m_Eccentricity, 0.0) != 0) {                                                                     // eccentricity = 0.0?
                                                                                                                                // no - circularise
                // conserve angular momentum
                // use J = m1 * m2 * sqrt(G * a * (1 - e^2) / (m1 + m2))

                double M         = m_Star1->Mass() + m_Star2->Mass();
                double m1m2      = m_Star1->Mass() * m_Star2->Mass();
                m_SemiMajorAxis *= 16.0 * m1m2 * m1m2 / (M * M * M * M) * (1.0 - (m_Eccentricity * m_Eccentricity));            // circularise; conserve angular momentum
                m_Eccentricity   = 0.0;                                                                                         // now circular
            }
            
            m_Star1->InitialiseMassTransfer(m_CEDetails.CEEnow, m_SemiMajorAxis, m_Eccentricity);                               // re-initialise mass transfer for star1
            m_Star2->InitialiseMassTransfer(m_CEDetails.CEEnow, m_SemiMajorAxis, m_Eccentricity);                               // re-initialise mass transfer for star2

            m_MassTransfer     = false;                                                                                         // no mass transfer
            m_CEDetails.CEEnow = false;                                                                                         // no common envelope
        }
        else {                                                                                                                  // not both CH, so ...
		    m_MassTransfer     = true;                                                                                          // ... mass transfer
            m_CEDetails.CEEnow = false;                                                                                         // no common envelope

		    if (OPTIONS->CirculariseBinaryDuringMassTransfer()) {                                                               // circularise binary
                m_SemiMajorAxis *= OPTIONS->AngularMomentumConservationDuringCircularisation()                                  // yes - conserve angular momentum?
                                        ? (1.0 - (m_Eccentricity * m_Eccentricity))                                             // yes - conserve angular momentum
                                        : (1.0 - m_Eccentricity);                                                               // no - angular momentum not conserved, circularise at periapsis

			    m_Eccentricity = 0.0;

                m_Star1->InitialiseMassTransfer(m_CEDetails.CEEnow, m_SemiMajorAxis, m_Eccentricity);                           // re-initialise mass transfer for star1
                m_Star2->InitialiseMassTransfer(m_CEDetails.CEEnow, m_SemiMajorAxis, m_Eccentricity);                           // re-initialise mass transfer for star2
                
			    // Update previous timestep values to those of the circularised binary to serve as a baseline for future updates.
			    m_SemiMajorAxisPrev = m_SemiMajorAxis;
			    m_EccentricityPrev  = m_Eccentricity;
		    }
        }
    }
    else {
        m_MassTransfer     = false;                                                                                             // no mass transfer
        m_CEDetails.CEEnow = false;                                                                                             // no common envelope
    }

    m_aMassTransferDiff = 0.0;                                                                                                  // iniitially - no change to orbit (semi-major axis) due to mass transfer
}


/*
 * Calculate the total energy of the binary
 *
 * The energy consists of the spin kinetic energies of the two stars, the kinetic energy of the binary, and the gravitational potential energy of the binary
 *
 *
 * double CalculateTotalEnergy(const double p_SemiMajorAxis,
 *                             const double p_Star1Mass,
 *                             const double p_Star2Mass,
 *                             const double p_Star1SpinAngularVelocity,
 *                             const double p_Star2SpinAngularVelocity,
 *                             const double p_Star1MomentOfInertia,
 *                             const double p_Star2MomentOfInertia)
 *
 * @param   [IN]    p_SemiMajorAxis             Semi-major axis of the binary
 * @param   [IN]    p_Star1Mass                 Mass of star 1
 * @param   [IN]    p_Star2Mass                 Mass of star 2
 * @param   [IN]    p_Star1SpinAngularVelocity  Spin angular velocity of star 1
 * @param   [IN]    p_Star2SpinAngularVelocity  Spin angular velocity of star 2
 * @param   [IN]    p_Star1MomentOfInertia      Moment of inertia of star 1
 * @param   [IN]    p_Star2MomentOfInertia      Moment of inertia of star 2
 * @return                                      Total energy of the binary
 */
double BaseBinaryStar::CalculateTotalEnergy(const double p_SemiMajorAxis,
                                            const double p_Star1Mass,
                                            const double p_Star2Mass,
                                            const double p_Star1SpinAngularVelocity,
                                            const double p_Star2SpinAngularVelocity,
                                            const double p_Star1MomentOfInertia,
                                            const double p_Star2MomentOfInertia) const {

	double w1_2 = p_Star1SpinAngularVelocity * p_Star1SpinAngularVelocity;
	double w2_2 = p_Star2SpinAngularVelocity * p_Star2SpinAngularVelocity;

	return 0.5 * ((p_Star1MomentOfInertia * w1_2) + (p_Star2MomentOfInertia * w2_2) - (G_AU_Msol_yr * p_Star1Mass * p_Star2Mass / p_SemiMajorAxis));
}


/*
 * Calculate the angular momentum of the binary
 *
 * The angular momentum consists of the spin angular momenta of the two stars and the orbital angular momentum of the binary
 *
 *
 * double CalculateAngularMomentum(const double p_SemiMajorAxis,
 *                                 const double p_Eccentricity,
 *                                 const double p_Star1Mass,
 *                                 const double p_Star2Mass,
 *                                 const double p_Star1SpinAngularVelocity,
 *                                 const double p_Star1SpinAngularVelocity,
 *                                 const double p_Star1MomentOfInertia,
 *                                 const double p_Star2MomentOfInertia)
 *
 * @param   [IN]    p_SemiMajorAxis             Semi-major axis of the binary
 * @param   [IN]    p_Eccentricity              Eccentricity of the binary
 * @param   [IN]    p_Star1Mass                 Mass of the primary
 * @param   [IN]    p_Star2Mass                 Mass of the secondary
 * @param   [IN]    p_Star1SpinAngularVelocity  Orbital frequency of the primary
 * @param   [IN]    p_Star1SpinAngularVelocity  Orbital frequency of the secondary
 * @param   [IN]    p_Star1MomentOfInertia      Moment of inertia of the primary
 * @param   [IN]    p_Star2MomentOfInertia      Moment of inertia of the secondary
 * @return                                      Angular momentum of the binary
 */
double BaseBinaryStar::CalculateAngularMomentum(const double p_SemiMajorAxis,
                                                const double p_Eccentricity,
                                                const double p_Star1Mass,
                                                const double p_Star2Mass,
                                                const double p_Star1SpinAngularVelocity,
                                                const double p_Star2SpinAngularVelocity,
                                                const double p_Star1MomentOfInertia,
                                                const double p_Star2MomentOfInertia) const {

    double Jorb = CalculateOrbitalAngularMomentum(p_Star1Mass, p_Star2Mass, p_SemiMajorAxis, p_Eccentricity);

    return (p_Star1MomentOfInertia * p_Star1SpinAngularVelocity) + (p_Star2MomentOfInertia * p_Star2SpinAngularVelocity) + Jorb;
}


/*
 * Calculate total energy and angular momentum of the binary
 *
 * Calls CalculateTotalEnergy() and CalculateAngularMomentum()
 * Updates class member variables
 *
 *
 * void CalculateEnergyAndAngularMomentum()
 */
void BaseBinaryStar::CalculateEnergyAndAngularMomentum() {

    if (m_Star1->IsOneOf({ STELLAR_TYPE::MASSLESS_REMNANT }) || m_Star2->IsOneOf({ STELLAR_TYPE::MASSLESS_REMNANT })) return;

    // Calculate orbital energy and angular momentum
    m_OrbitalEnergyPrev          = m_OrbitalEnergy;
    m_OrbitalAngularMomentumPrev = m_OrbitalAngularMomentum;
    m_TotalAngularMomentumPrev   = m_TotalAngularMomentum;

    double totalMass             = m_Star1->Mass() + m_Star2->Mass();
    double reducedMass           = (m_Star1->Mass() * m_Star2->Mass()) / totalMass;

    m_OrbitalEnergy              = CalculateOrbitalEnergy(reducedMass, totalMass, m_SemiMajorAxis);
    m_OrbitalAngularMomentum     = CalculateOrbitalAngularMomentum(m_Star1->Mass(), m_Star2->Mass(), m_SemiMajorAxis, m_Eccentricity);

    // Calculate total energy and angular momentum using regular conservation of energy, especially useful for checking tides and rotational effects
    m_TotalEnergy                = CalculateTotalEnergy();
    m_TotalAngularMomentum       = CalculateAngularMomentum();
}


/*
 * Resolve mass changes
 *
 * Applies mass changes to both stars
 * Updates attributes of both stars in response to mass changes
 * Calculates orbital velocity and semi-major axis of binary after mass changes
 * Calculate total energy and angular momentum of binary after mass changes
 *
 *
 * void ResolveMassChanges()
 *
 */
void BaseBinaryStar::ResolveMassChanges() {

    STELLAR_TYPE stellarType1 = m_Star1->StellarTypePrev();                                             // star 1 stellar type before updating attributes
    STELLAR_TYPE stellarType2 = m_Star2->StellarTypePrev();                                             // star 2 stellar type before updating attributes
    
    double extraAngularMomentumChangeOrbit = 0.0;

    // star1
    // determine if the star's mass has already been updated
    // (a sign that ResolveEnvelopeLossAndSwitch() has been called after the full envelope was stripped)
    // no need to resolve mass changes if the mass has already been updated
    if (utils::Compare(m_Star1->MassPrev(), m_Star1->Mass()) == 0) {                                    // resolve mass changes if mass not already updated
        double massChange = m_Star1->MassLossDiff() + m_Star1->MassTransferDiff();                      // mass change due to winds and mass transfer
    
        if (utils::Compare(massChange, 0.0) != 0) {                                                     // winds/mass transfer changes mass?
            // yes - calculate new angular momentum
            if(utils::Compare(massChange, 0.0) < 0) {
                double angularMomentumChangeStar = (2.0 / 3.0) * massChange * m_Star1->Radius() * RSOL_TO_AU * m_Star1->Radius() * RSOL_TO_AU * m_Star1->Omega();
                extraAngularMomentumChangeOrbit -= angularMomentumChangeStar;
                // update mass of star according to mass loss and mass transfer, then update age accordingly
                (void)m_Star1->UpdateAttributes(massChange, 0.0);                                       // update mass for star
                m_Star1->UpdateInitialMass();                                                           // update effective initial mass of star (MS, HG & HeMS)
                m_Star1->UpdateAgeAfterMassLoss();                                                      // update age of star
                m_Star1->ApplyMassTransferRejuvenationFactor();                                         // apply age rejuvenation factor for star
                m_Star1->UpdateAttributes(0.0, 0.0, true);
                m_Star1->SetAngularMomentum(m_Star1->AngularMomentum() + angularMomentumChangeStar);
            }
            
            if(utils::Compare(massChange, 0.0) > 0)                                                     // check if star has super-Keplerian angular momentum after mass gain and adjust orbit
                extraAngularMomentumChangeOrbit += ResolveAccretionAngularMomentumGain(m_Star1, m_Star2, massChange);
        }
    }
        
    // rinse and repeat for star2
    // determine if the star's mass has already been updated
    // (a sign that ResolveEnvelopeLossAndSwitch() has been called after the full envelope was stripped)
    // no need to resolve mass changes if the mass has already been updated
    if (utils::Compare(m_Star2->MassPrev(), m_Star2->Mass()) == 0) {                                    // resolve mass changes if mass not already updated
        double massChange = m_Star2->MassLossDiff() + m_Star2->MassTransferDiff();                      // mass change due to winds and mass transfer
        if (utils::Compare(massChange, 0.0) != 0) {                                                     // winds/mass transfer changes mass?
            // yes - calculate new angular momentum; assume accretor is adding angular momentum from a circular orbit at the stellar radius
            if(utils::Compare(massChange, 0.0) < 0) {
                double angularMomentumChangeStar = (2.0 / 3.0) * massChange * m_Star2->Radius() * RSOL_TO_AU * m_Star2->Radius() * RSOL_TO_AU * m_Star2->Omega();
                extraAngularMomentumChangeOrbit -= angularMomentumChangeStar;
                // update mass of star according to mass loss and mass transfer, then update age accordingly
                (void)m_Star2->UpdateAttributes(massChange, 0.0);                                       // update mass for star
                m_Star2->UpdateInitialMass();                                                           // update effective initial mass of star (MS, HG & HeMS)
                m_Star2->UpdateAgeAfterMassLoss();                                                      // update age of star
                m_Star2->ApplyMassTransferRejuvenationFactor();                                         // apply age rejuvenation factor for star
                m_Star2->UpdateAttributes(0.0, 0.0, true);
                m_Star2->SetAngularMomentum(m_Star2->AngularMomentum() + angularMomentumChangeStar);
            }
            
            if(utils::Compare(massChange, 0.0) > 0)                                                     // check if star has super-Keplerian angular momentum after mass gain and adjust orbit
                extraAngularMomentumChangeOrbit += ResolveAccretionAngularMomentumGain(m_Star2, m_Star1, massChange);
        }
    }

    // update binary separation, but only if semimajor axis not already infinite and binary does not contain a massless remnant
    // JR: note, this will (probably) fail if option --fp-error-mode is not OFF (the calculation that resulted in m_SemiMajorAxis = inf will (probably) result in a trap)
    if (std::isfinite(m_SemiMajorAxis) && !HasOneOf({STELLAR_TYPE::MASSLESS_REMNANT})) {
        m_SemiMajorAxis = m_SemiMajorAxisPrev + m_aMassLossDiff + m_aMassTransferDiff+m_aAblationMassLossDiff;
        // account for the angular momentum change of the stars to really conserve total angular momentum
        // this could mean that a donor no longer precisely fills its Roche lobe
        double orbitalAngularMomentum = CalculateOrbitalAngularMomentum(m_Star1->Mass(), m_Star2->Mass(), m_SemiMajorAxis, m_Eccentricity);
        double fractionalChangeAngularMomentum = extraAngularMomentumChangeOrbit / orbitalAngularMomentum;
        if (utils::Compare(fractionalChangeAngularMomentum, -1.0) <= 0) {
            THROW_ERROR(ERROR::ADDED_EXCESS_AM_TO_STARS);                                               // throw error
        }
        else {
            m_SemiMajorAxis = m_SemiMajorAxis * (1.0 + fractionalChangeAngularMomentum) * (1.0 + fractionalChangeAngularMomentum); // angular momentum is proportional to the square root of the semimajor axis
        }
    }
    
    // envelope ejection for convective envelope stars exceeding threshold luminosity to mass ratio: 
    // assume the entire envelope was lost on timescales long relative to the orbit
    if (m_Star1->EnvelopeJustExpelledByPulsations() || m_Star2->EnvelopeJustExpelledByPulsations()) {
        // update separation in response to pulsational mass loss
        m_SemiMajorAxis *= ((m_Star1->MassPrev() + m_Star2->MassPrev()) / (m_Star1->Mass() + m_Star2->Mass())); // conserve a*M
        m_Star1->ResetEnvelopeExpulsationByPulsations();
        m_Star2->ResetEnvelopeExpulsationByPulsations();
    }

    CalculateEnergyAndAngularMomentum();                                                                // perform energy and angular momentum calculations

    if ((m_Star1->StellarType() != stellarType1) || (m_Star2->StellarType() != stellarType2)) {         // stellar type change?
        (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::STELLAR_TYPE_CHANGE_DURING_MASS_RESOLUTION); // yes - print (log) detailed output
    }
}


/*
 * Resolve stellar gain of angular momentum through accretion
 *
 * Assume accretor is adding angular momentum from a circular orbit at the stellar radius
 *
 * Adjust stellar rotation and determine how much excess angular momentum is deposited into the orbit (or removed from it to spin up the accretor)
 * May limit the amount of accreted mass depending on the ResponseToSpinUp():
 * KEPLERIAN_LIMIT forces mass transfer to become non-conservative once star (approximately) reaches super-critical rotation
 * Under TRANSFER_TO_ORBIT, the star continues to accrete, but excess angular momentum is deposited in the orbit
 * NO_LIMIT allows arbitrary super-critical accretion, to match legacy choices
 *
 * double ResolveAccretionAngularMomentumGain(BinaryConstituentStar *p_Accretor, BinaryConstituentStar *p_Donor, double p_MassChange)
 *
 * @param   [IN]    p_Accretor                  Pointer to accretor
 * @param   [IN]    p_Donor                     Pointer to donor
 * @param   [IN]    p_MassChange                Desired amount of mass gain
 * @return                                      Change in orbital angular momentum due to accretion-induced spin-up
 */
double BaseBinaryStar::ResolveAccretionAngularMomentumGain(BinaryConstituentStar *p_Accretor, BinaryConstituentStar *p_Donor, double p_MassChange) {
    
    double extraAngularMomentumChangeOrbit = 0.0;                                                           // return value

    double angularMomentumChangeStar;
    switch (OPTIONS->ResponseToSpinUp()) {
        
        case RESPONSE_TO_SPIN_UP::KEPLERIAN_LIMIT: {
            double keplerianFrequency       = p_Accretor->OmegaBreak();                                     // ignore mass and radius change at this stage
            double maxAngularMomentumGain   = p_Accretor->CalculateMomentOfInertiaAU() * keplerianFrequency - p_Accretor->AngularMomentum();
            double maxMassGain              = maxAngularMomentumGain / sqrt(G_AU_Msol_yr * p_Accretor->Mass() * p_Accretor->Radius() * RSOL_TO_AU);
            double massLost                 = std::max(p_MassChange - maxMassGain, 0.0);
            p_MassChange                    = std::min(p_MassChange, maxMassGain);
            angularMomentumChangeStar       = p_MassChange * sqrt(G_AU_Msol_yr * p_Accretor->Mass() * p_Accretor->Radius() * RSOL_TO_AU);
            extraAngularMomentumChangeOrbit = - angularMomentumChangeStar - massLost * (p_Donor->Mass()/p_Accretor->Mass()) * CalculateOrbitalAngularMomentum(p_Accretor->Mass(), p_Donor->Mass(), m_SemiMajorAxis, m_Eccentricity) / (p_Accretor->Mass() + p_Donor->Mass());                  // assumes isotropic re-emission of excess mass loss from the accretor; does not account for changing orbital angular momentum (second-order)
            (void)p_Accretor->UpdateAttributes(p_MassChange, 0.0);                                          // update mass for star
            p_Accretor->UpdateInitialMass();                                                                // update effective initial mass of star (MS, HG & HeMS)
            p_Accretor->UpdateAgeAfterMassLoss();                                                           // update age of star
            p_Accretor->ApplyMassTransferRejuvenationFactor();                                              // apply age rejuvenation factor for star
            p_Accretor->UpdateAttributes(0.0, 0.0, true);
            p_Accretor->SetAngularMomentum(p_Accretor->AngularMomentum() + angularMomentumChangeStar);      // note that because stellar properties have been updated, the actual angular momentum may be slightly over or under the Keplerian limit
        } break;
        
        case RESPONSE_TO_SPIN_UP::TRANSFER_TO_ORBIT: {
            double initialAngularMomentum = p_Accretor->AngularMomentum();
            (void)p_Accretor->UpdateAttributes(p_MassChange, 0.0);                                          // update mass for star
            p_Accretor->UpdateInitialMass();                                                                // update effective initial mass of star (MS, HG & HeMS)
            p_Accretor->UpdateAgeAfterMassLoss();                                                           // update age of star
            p_Accretor->ApplyMassTransferRejuvenationFactor();                                              // apply age rejuvenation factor for star
            p_Accretor->UpdateAttributes(0.0, 0.0, true);
            double keplerianFrequency = p_Accretor->OmegaBreak();
            double maxAngularMomentum = p_Accretor->CalculateMomentOfInertiaAU() * keplerianFrequency;
            angularMomentumChangeStar = p_MassChange * sqrt(G_AU_Msol_yr * p_Accretor->Mass() * p_Accretor->Radius() * RSOL_TO_AU);
            p_Accretor->SetAngularMomentum(std::min(m_Accretor->AngularMomentum() + angularMomentumChangeStar, maxAngularMomentum));
            extraAngularMomentumChangeOrbit = - (p_Accretor->AngularMomentum() - initialAngularMomentum);
        } break;
            
        case RESPONSE_TO_SPIN_UP::NO_LIMIT: {
            (void)p_Accretor->UpdateAttributes(p_MassChange, 0.0);                                          // update mass for star
            p_Accretor->UpdateInitialMass();                                                                // update effective initial mass of star (MS, HG & HeMS)
            p_Accretor->UpdateAgeAfterMassLoss();                                                           // update age of star
            p_Accretor->ApplyMassTransferRejuvenationFactor();                                              // apply age rejuvenation factor for star
            p_Accretor->UpdateAttributes(0.0, 0.0, true);
            angularMomentumChangeStar = p_MassChange * sqrt(G_AU_Msol_yr * p_Accretor->Mass() * p_Accretor->Radius() * RSOL_TO_AU);
            p_Accretor->SetAngularMomentum(m_Accretor->AngularMomentum() + angularMomentumChangeStar);
            extraAngularMomentumChangeOrbit = -angularMomentumChangeStar;
        } break;
        
        default:                                                                                        // unknown prescription
            // the only way this can happen is if someone added a RESPONSE_TO_SPIN_UP
            // and it isn't accounted for in this code.  We should not default here, with or without a warning.
            // We are here because the user chose a prescription this code doesn't account for, and that should
            // be flagged as an error and result in termination of the evolution of the binary.
            // The correct fix for this is to add code for the missing prescription or, if the missing
            // prescription is superfluous, remove it from the option.
        
            THROW_ERROR(ERROR::UNKNOWN_RESPONSE_TO_SPIN_UP);
    }

    return extraAngularMomentumChangeOrbit;
}


/*
 * Process tides if required
 *
 * 
 * void BaseBinaryStar::ProcessTides(const double p_Dt)
 *
 * @param   [in]        p_Dt                    Timestep (in Myr)
 */
void BaseBinaryStar::ProcessTides(const double p_Dt) {

    if (!m_Unbound) {                                                                                                           // binary bound?
                                                                                                                                // yes - process tides if enabled
        double omega = OrbitalAngularVelocity();
        
        switch (OPTIONS->TidesPrescription()) {                                                                                 // which tides prescription?
            case TIDES_PRESCRIPTION::NONE: {                                                                                    // NONE - tides not enabled
            
                // do nothing, except for CHE stars which are allowed to remain CHE

                // if at least one star is CHE, then circularize the binary and synchronize only the CHE stars conserving total angular momentum
                if (OPTIONS->CHEMode() != CHE_MODE::NONE && HasOneOf({STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS})) {                 // one CHE star?
                    double cheI1   = 0.0;
                    double cheI2   = 0.0;
                    double cheLtot = CalculateOrbitalAngularMomentum(m_Star1->Mass(), m_Star2->Mass(), m_SemiMajorAxis, m_Eccentricity);

                    if (m_Star1->StellarType() == STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS) {
                        cheI1    = m_Star1->CalculateMomentOfInertiaAU();
                        cheLtot += m_Star1->AngularMomentum();
                    }
			
                    if (m_Star2->StellarType() == STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS) {
                        cheI2    = m_Star2->CalculateMomentOfInertiaAU();
                        cheLtot += m_Star2->AngularMomentum();
                    }

                    double omegaSync = OmegaAfterSynchronisation(m_Star1->Mass(), m_Star2->Mass(), cheI1, cheI2, cheLtot, omega);
                    if (omegaSync >= 0.0) {                                                                                     // root found? (don't use utils::Compare() here)
                                                                                                                                // yes
                        if (m_Star1->StellarType() == STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS){m_Star1->SetOmega(omegaSync);}
                        if (m_Star2->StellarType() == STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS){m_Star2->SetOmega(omegaSync);}        
                                                                                
                        m_SemiMajorAxis = std::cbrt(G_AU_Msol_yr * (m_Star1->Mass() + m_Star2->Mass()) / omegaSync / omegaSync); // re-calculate semi-major axis
                        m_Eccentricity           = 0.0;                                                                         // circularise
                        m_TotalAngularMomentum   = CalculateAngularMomentum();                                                  // re-calculate total angular momentum
                        m_OrbitalAngularMomentum = CalculateOrbitalAngularMomentum(m_Star1->Mass(), m_Star2->Mass(), m_SemiMajorAxis, m_Eccentricity);
                    }
                    else {                                                                                                      // no (real) root found, synchronize CHE stars ignoring angular momentum conservation
                        if (m_Star1->StellarType() == STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS){m_Star1->SetOmega(omega);}
                        if (m_Star2->StellarType() == STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS){m_Star2->SetOmega(omega);}
                    }
                }
                    
            } break;
        
            case TIDES_PRESCRIPTION::KAPIL2026: {                                                                               // KAPIL2026

                // Evolve binary semi-major axis, eccentricity, and spin of each star based on Kapil et al., 2026
                double jTotPrev   = CalculateAngularMomentum(); 

                DBL_DBL_DBL_DBL ImKnm1_tidal   = m_Star1->CalculateImKnmTidal(omega, m_SemiMajorAxis, m_Star2->Mass());
                DBL_DBL_DBL_DBL ImKnm2_tidal   = m_Star2->CalculateImKnmTidal(omega, m_SemiMajorAxis, m_Star1->Mass());

                double DSemiMajorAxis1Dt_tidal = CalculateDSemiMajorAxisTidalDt(ImKnm1_tidal, m_Star1);                                                                        // change in semi-major axis from star1
                double DSemiMajorAxis2Dt_tidal = CalculateDSemiMajorAxisTidalDt(ImKnm2_tidal, m_Star2);                                                                        // change in semi-major axis from star2

                double DEccentricity1Dt_tidal  = CalculateDEccentricityTidalDt(ImKnm1_tidal, m_Star1);                                                                         // change in eccentricity from star1
                double DEccentricity2Dt_tidal  = CalculateDEccentricityTidalDt(ImKnm2_tidal, m_Star2);                                                                         // change in eccentricity from star2

                double DOmega1Dt_tidal         = CalculateDOmegaTidalDt(ImKnm1_tidal, m_Star1);                                                                                // change in spin from star1
                double DOmega2Dt_tidal         = CalculateDOmegaTidalDt(ImKnm2_tidal, m_Star2);                                                                                // change in spin from star2
                                
                // limit change in stellar and orbital properties from tides to a maximum fraction of the current value
                double fraction_tidal_change = 1.0;
                fraction_tidal_change = std::min(fraction_tidal_change, std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * OrbitalAngularVelocity() / (DOmega1Dt_tidal * p_Dt * MYR_TO_YEAR)));
                fraction_tidal_change = std::min(fraction_tidal_change, std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * OrbitalAngularVelocity() / (DOmega2Dt_tidal * p_Dt * MYR_TO_YEAR)));
                fraction_tidal_change = std::min(fraction_tidal_change, std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * m_SemiMajorAxis / ((DSemiMajorAxis1Dt_tidal + DSemiMajorAxis2Dt_tidal) * p_Dt * MYR_TO_YEAR)));
                fraction_tidal_change = std::min(fraction_tidal_change, std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * m_Eccentricity / ((DEccentricity1Dt_tidal + DEccentricity2Dt_tidal) * p_Dt * MYR_TO_YEAR)));
                  
                m_SemiMajorAxis          = m_SemiMajorAxis + fraction_tidal_change * ((DSemiMajorAxis1Dt_tidal + DSemiMajorAxis2Dt_tidal) * p_Dt * MYR_TO_YEAR);         // evolve separation
                m_Eccentricity           = m_Eccentricity + fraction_tidal_change * ((DEccentricity1Dt_tidal + DEccentricity2Dt_tidal) * p_Dt * MYR_TO_YEAR);            // evolve eccentricity
                

                // correct stellar spins by an overall constant to enforce total angular momentum conservation while preserving spin ratio
                // corrective_factor  = (L_orb_i + I*omega1_i + I*omega2_i - L_orb_f) / (I1*omega1_f + I2*omega2_f)
                // corrective_factor should be 1.0 if angular momentum is conserved properly by the secular equations
                double angular_momentum_orbital   = CalculateOrbitalAngularMomentum(m_Star1->Mass(), m_Star2->Mass(), m_SemiMajorAxis, m_Eccentricity); 
                double omega1Proposed = m_Star1->Omega() + fraction_tidal_change * (DOmega1Dt_tidal * p_Dt * MYR_TO_YEAR);                                                    // evolve star 1 spin
                double omega2Proposed = m_Star2->Omega() + fraction_tidal_change * (DOmega2Dt_tidal * p_Dt * MYR_TO_YEAR);                                                    // evolve star 2 spin
                double omega_corrective_factor = (jTotPrev - angular_momentum_orbital) / (m_Star1->CalculateMomentOfInertiaAU() * omega1Proposed + m_Star2->CalculateMomentOfInertiaAU() * omega2Proposed);
                omega_corrective_factor = std::isinf(omega_corrective_factor) || std::isnan(omega_corrective_factor) ? 1.0 : omega_corrective_factor;
                
                m_Star1->SetOmega(omega1Proposed * omega_corrective_factor);
                m_Star2->SetOmega(omega2Proposed * omega_corrective_factor);

                m_CircularizationTimescale  = - m_Eccentricity /  (DEccentricity1Dt_tidal + DEccentricity2Dt_tidal) * YEAR_TO_MYR;                                       // Circularization timescale in Myr (for output files)
                m_CircularizationTimescale  =   (std::isnan(m_CircularizationTimescale) || std::isinf(m_CircularizationTimescale))? 0.0 : m_CircularizationTimescale;    // check for NaN or Inf for circular binaries
                
                m_SynchronizationTimescale1 = - (m_Star1->Omega() - omega) / DOmega1Dt_tidal * YEAR_TO_MYR;                                                              // Synchronization timescale for Star1 in Myr (for output files)
                m_SynchronizationTimescale1 =   (std::isnan(m_SynchronizationTimescale1) || std::isinf(m_SynchronizationTimescale1))? 0.0 : m_SynchronizationTimescale1; // check for NaN or Inf for synchronized binaries
                
                m_SynchronizationTimescale2 = - (m_Star2->Omega() - omega) / DOmega2Dt_tidal * YEAR_TO_MYR;                                                              // Synchronization timescale for Star2 in Myr (for output files)
                m_SynchronizationTimescale2 =   (std::isnan(m_SynchronizationTimescale2) || std::isinf(m_SynchronizationTimescale2))? 0.0 : m_SynchronizationTimescale2; // check for NaN or Inf for synchronized binaries

                m_TotalAngularMomentum   = CalculateAngularMomentum();                                                                                                      // re-calculate angular momenta
                m_OrbitalAngularMomentum = CalculateOrbitalAngularMomentum(m_Star1->Mass(), m_Star2->Mass(), m_SemiMajorAxis, m_Eccentricity);

            } break;

            case TIDES_PRESCRIPTION::PERFECT: {                                                                                 // PERFECT

                // find omega assuming instantaneous synchronisation
                // use current value of omega as best guess for root

                double omega = OmegaAfterSynchronisation(m_Star1->Mass(), m_Star2->Mass(), m_Star1->CalculateMomentOfInertiaAU(), m_Star2->CalculateMomentOfInertiaAU(), m_TotalAngularMomentum, OrbitalAngularVelocity());

                if (omega >= 0.0) {                                                                                             // root found? (don't use utils::Compare() here)
                                                                                                                                // yes
                    m_Star1->SetOmega(omega);                                                                                   // synchronise star 1
                    m_Star2->SetOmega(omega);                                                                                   // synchronise star 2

                    m_SemiMajorAxis          = std::cbrt(G_AU_Msol_yr * (m_Star1->Mass() + m_Star2->Mass()) / omega / omega);   // re-calculate semi-major axis
                    m_Eccentricity           = 0.0;                                                                             // circularise
                    m_TotalAngularMomentum   = CalculateAngularMomentum();                                                      // re-calculate total angular momentum
                    m_OrbitalAngularMomentum = CalculateOrbitalAngularMomentum(m_Star1->Mass(), m_Star2->Mass(), m_SemiMajorAxis, m_Eccentricity);
                }
                else {                                                                                                          // no (real) root found
                    
                    // no real root found - push the binary to a common envelope
                    // place the constituent star closest to RLOF at RLOF and use that to
                    // calculate semi-major axis, then use that to calculate omega
                    
                    double ratio1 = m_Star1->StarToRocheLobeRadiusRatio(m_SemiMajorAxis, m_Star1->Mass());                      // star 1 ratio of radius to Roche lobe radius
                    double ratio2 = m_Star2->StarToRocheLobeRadiusRatio(m_SemiMajorAxis, m_Star2->Mass());                      // star 2 ratio of radius to Roche lobe radius
                    
                    double radius;
                    double mass1;
                    double mass2;
                    if (ratio1 >= ratio2) {                                                                                     // star 1 closer to RLOF than star 2 (or same)?
                        radius = m_Star1->Radius();                                                                             // yes - use star 1 to calculate semi-major axis at RLOF
                        mass1  = m_Star1->Mass();
                        mass2  = m_Star2->Mass();
                    }
                    else {                                                                                                      // no - star 2 closer to RLOF than star 1
                        radius = m_Star2->Radius();                                                                             // use star 2 to calculate semi-major axis at RLOF
                        mass1  = m_Star2->Mass();
                        mass2  = m_Star1->Mass();
                    }
                    
                    m_Eccentricity  = 0.0;                                                                                      // assume circular
                    m_SemiMajorAxis = radius * RSOL_TO_AU / CalculateRocheLobeRadius_Static(mass1, mass2);                      // new semi-major axis - should tip into CE
                }
            } break;

            case TIDES_PRESCRIPTION::ZAHN1977: {                                                                          
                // Evolve binary semi-major axis, eccentricity, and spin of each star based on Zahn (1977)
                double envMass1, envMassMax1;
                std::tie(envMass1, envMassMax1) = m_Star1->CalculateConvectiveEnvelopeMass();

                double envMass2, envMassMax2;
                std::tie(envMass2, envMassMax2) = m_Star2->CalculateConvectiveEnvelopeMass();

                double pOrbital = _2_PI / omega;
                double pSpin1   = _2_PI / m_Star1->Omega();
                double pSpin2   = _2_PI / m_Star2->Omega();
                double pTid1 = 1 / std::abs(1.0 / pOrbital - 1.0 / pSpin1);
                double pTid2 = 1 / std::abs(1.0 / pOrbital - 1.0 / pSpin2);

                double tauConv1 = m_Star1->CalculateEddyTurnoverTimescale();
                double tauConv2 = m_Star2->CalculateEddyTurnoverTimescale();

                double fConv1 = std::min(1.0, std::pow(pTid1 / (2.0 * tauConv1), 2));
                double fConv2 = std::min(1.0, std::pow(pTid2 / (2.0 * tauConv2), 2));
                double kOverT1 = (2.0 / 21.0) * (fConv1 / tauConv1) * (envMass1 / m_Star1->Mass());
                double kOverT2 = (2.0 / 21.0) * (fConv2 / tauConv2) * (envMass2 / m_Star2->Mass());

                kOverT1 = std::isinf(kOverT1) ? 0.0 : kOverT1; // check for inf caused by zero tau_conv
                kOverT2 = std::isinf(kOverT2) ? 0.0 : kOverT2; // check for inf caused by zero tau_conv

                double R1_AU = m_Star1->Radius() * RSOL_TO_AU;
                double R2_AU = m_Star2->Radius() * RSOL_TO_AU;

                double omega1 = m_Star1->Omega();
                double omega2 = m_Star2->Omega();

                double E2_Dynamical_Zahn1      = 1.592 * std::pow(10, -9) * std::pow(m_Star1->Mass(), 2.84); // From Hurley, et al. (2002), Eq. (43)
                double E2_Dynamical_Zahn2      = 1.592 * std::pow(10, -9) * std::pow(m_Star2->Mass(), 2.84); // From Hurley, et al. (2002), Eq. (43)

                double w10 = 1.0 * omega;

                double w12_1 = (1.0 * omega - 2.0 * omega1);
                double w12_2 = (1.0 * omega - 2.0 * omega2);

                double w22_1 = (2.0 * omega - 2.0 * omega1);
                double w22_2 = (2.0 * omega - 2.0 * omega2);

                double w32_1 = (3.0 * omega - 2.0 * omega1);
                double w32_2 = (3.0 * omega - 2.0 * omega2);
                
                // Compute equilibrium tidal Love numbers based on Zahn (1977), Eq. (4.1), (4.2)
                double ImK22_Zahn_Equilibrium1 = 2.0 * kOverT1 * (R1_AU * R1_AU * R1_AU / (G_AU_Msol_yr * m_Star1->Mass())) * w22_1;    
                ImK22_Zahn_Equilibrium1        = std::isnan(ImK22_Zahn_Equilibrium1) ? 0.0 : ImK22_Zahn_Equilibrium1; // check for NaN
                double ImK22_Zahn_Equilibrium2 = 2.0 * kOverT2 * (R2_AU * R2_AU * R2_AU / (G_AU_Msol_yr * m_Star2->Mass())) * w22_2;   
                ImK22_Zahn_Equilibrium2        = std::isnan(ImK22_Zahn_Equilibrium2) ? 0.0 : ImK22_Zahn_Equilibrium2; // check for NaN

                double ImK10_Zahn_Equilibrium1 = 2.0 * kOverT1 * (R1_AU * R1_AU * R1_AU / (G_AU_Msol_yr * m_Star1->Mass())) * w10; 
                ImK10_Zahn_Equilibrium1 = std::isnan(ImK10_Zahn_Equilibrium1) ? 0.0 : ImK10_Zahn_Equilibrium1; // check for NaN
                double ImK10_Zahn_Equilibrium2 = 2.0 * kOverT2 * (R2_AU * R2_AU * R2_AU / (G_AU_Msol_yr * m_Star2->Mass())) * w10; 
                ImK10_Zahn_Equilibrium2 = std::isnan(ImK10_Zahn_Equilibrium2) ? 0.0 : ImK10_Zahn_Equilibrium2; // check for NaN

                double ImK12_Zahn_Equilibrium1 = 2.0 * kOverT1 * (R1_AU * R1_AU * R1_AU / (G_AU_Msol_yr * m_Star1->Mass())) * w12_1;
                ImK12_Zahn_Equilibrium1 = std::isnan(ImK12_Zahn_Equilibrium1) ? 0.0 : ImK12_Zahn_Equilibrium1; // check for NaN
                double ImK12_Zahn_Equilibrium2 = 2.0 * kOverT2 * (R2_AU * R2_AU * R2_AU / (G_AU_Msol_yr * m_Star2->Mass())) * w12_2;
                ImK12_Zahn_Equilibrium2 = std::isnan(ImK12_Zahn_Equilibrium2) ? 0.0 : ImK12_Zahn_Equilibrium2; // check for NaN

                double ImK32_Zahn_Equilibrium1 = 2.0 * kOverT1 * (R1_AU * R1_AU * R1_AU / (G_AU_Msol_yr * m_Star1->Mass())) * w32_1;
                ImK32_Zahn_Equilibrium1 = std::isnan(ImK32_Zahn_Equilibrium1) ? 0.0 : ImK32_Zahn_Equilibrium1; // check for NaN
                double ImK32_Zahn_Equilibrium2 = 2.0 * kOverT2 * (R2_AU * R2_AU * R2_AU / (G_AU_Msol_yr * m_Star2->Mass())) * w32_2;
                ImK32_Zahn_Equilibrium2 = std::isnan(ImK32_Zahn_Equilibrium2) ? 0.0 : ImK32_Zahn_Equilibrium2; // check for NaN

                // Compute dynamical tidal Love numbers based on Zahn (1977), Eq. (5.5)
                double ImK22_Zahn_Dynamical1   = std::copysign(1.0, w22_1) * E2_Dynamical_Zahn1 * std::pow(std::sqrt(R1_AU * R1_AU * R1_AU / (G_AU_Msol_yr * m_Star1->Mass())) * std::abs(w22_1), 8.0/3.0);
                ImK22_Zahn_Dynamical1          = std::isnan(ImK22_Zahn_Dynamical1) ? 0.0 : ImK22_Zahn_Dynamical1; // check for NaN
                double ImK22_Zahn_Dynamical2   = std::copysign(1.0, w22_2) * E2_Dynamical_Zahn2 * std::pow(std::sqrt(R2_AU * R2_AU * R2_AU / (G_AU_Msol_yr * m_Star2->Mass())) * std::abs(w22_2), 8.0/3.0);
                ImK22_Zahn_Dynamical2          = std::isnan(ImK22_Zahn_Dynamical2) ? 0.0 : ImK22_Zahn_Dynamical2; // check for NaN

                double ImK10_Zahn_Dynamical1   = std::copysign(1.0, w10) * E2_Dynamical_Zahn1 * std::pow(std::sqrt(R1_AU * R1_AU * R1_AU / (G_AU_Msol_yr * m_Star1->Mass())) * std::abs(w10), 8.0/3.0);
                ImK10_Zahn_Dynamical1          = std::isnan(ImK10_Zahn_Dynamical1) ? 0.0 : ImK10_Zahn_Dynamical1; // check for NaN
                double ImK10_Zahn_Dynamical2   =std::copysign(1.0, w10) *  E2_Dynamical_Zahn2 * std::pow(std::sqrt(R2_AU * R2_AU * R2_AU / (G_AU_Msol_yr * m_Star2->Mass())) * std::abs(w10), 8.0/3.0);
                ImK10_Zahn_Dynamical2          = std::isnan(ImK10_Zahn_Dynamical2) ? 0.0 : ImK10_Zahn_Dynamical2; // check for NaN

                double ImK12_Zahn_Dynamical1   = std::copysign(1.0, w12_1) * E2_Dynamical_Zahn1 * std::pow(std::sqrt(R1_AU * R1_AU * R1_AU / (G_AU_Msol_yr * m_Star1->Mass())) * std::abs(w12_1), 8.0/3.0);
                ImK12_Zahn_Dynamical1          = std::isnan(ImK12_Zahn_Dynamical1) ? 0.0 : ImK12_Zahn_Dynamical1; // check for NaN
                double ImK12_Zahn_Dynamical2   = std::copysign(1.0, w12_2) * E2_Dynamical_Zahn2 * std::pow(std::sqrt(R2_AU * R2_AU * R2_AU / (G_AU_Msol_yr * m_Star2->Mass())) * std::abs(w12_2), 8.0/3.0);
                ImK12_Zahn_Dynamical2          = std::isnan(ImK12_Zahn_Dynamical2) ? 0.0 : ImK12_Zahn_Dynamical2; // check for NaN
                
                double ImK32_Zahn_Dynamical1   = std::copysign(1.0, w32_1) * E2_Dynamical_Zahn1 * std::pow(std::sqrt(R1_AU * R1_AU * R1_AU / (G_AU_Msol_yr * m_Star1->Mass())) * std::abs(w32_1), 8.0/3.0);
                ImK32_Zahn_Dynamical1          = std::isnan(ImK32_Zahn_Dynamical1) ? 0.0 : ImK32_Zahn_Dynamical1; // check for NaN
                double ImK32_Zahn_Dynamical2   = std::copysign(1.0, w32_2) * E2_Dynamical_Zahn2 * std::pow(std::sqrt(R2_AU * R2_AU * R2_AU / (G_AU_Msol_yr * m_Star2->Mass())) * std::abs(w32_2), 8.0/3.0);
                ImK32_Zahn_Dynamical2          = std::isnan(ImK32_Zahn_Dynamical2) ? 0.0 : ImK32_Zahn_Dynamical2; // check for NaN
                
                // Combine equilibrium and dynamical tidal Love numbers
                DBL_DBL_DBL_DBL ImKnm1_tidal  = std::make_tuple(ImK10_Zahn_Equilibrium1+ImK10_Zahn_Dynamical1, ImK12_Zahn_Equilibrium1+ImK12_Zahn_Dynamical1, ImK22_Zahn_Equilibrium1 + ImK22_Zahn_Dynamical1, ImK32_Zahn_Equilibrium1 + ImK32_Zahn_Dynamical1);
                DBL_DBL_DBL_DBL ImKnm2_tidal  = std::make_tuple(ImK10_Zahn_Equilibrium2+ImK10_Zahn_Dynamical2, ImK12_Zahn_Equilibrium2+ImK12_Zahn_Dynamical2, ImK22_Zahn_Equilibrium2 + ImK22_Zahn_Dynamical2, ImK32_Zahn_Equilibrium2 + ImK32_Zahn_Dynamical2);

                // Perform secular evolution due to tides
                double DSemiMajorAxis1Dt_tidal = CalculateDSemiMajorAxisTidalDt(ImKnm1_tidal, m_Star1);                                                                  // change in semi-major axis from star1
                double DSemiMajorAxis2Dt_tidal = CalculateDSemiMajorAxisTidalDt(ImKnm2_tidal, m_Star2);                                                                  // change in semi-major axis from star2

                double DEccentricity1Dt_tidal  = CalculateDEccentricityTidalDt(ImKnm1_tidal, m_Star1);                                                                   // change in eccentricity from star1
                double DEccentricity2Dt_tidal  = CalculateDEccentricityTidalDt(ImKnm2_tidal, m_Star2);                                                                   // change in eccentricity from star2

                double DOmega1Dt_tidal         = CalculateDOmegaTidalDt(ImKnm1_tidal, m_Star1);                                                                          // change in spin from star1
                double DOmega2Dt_tidal         = CalculateDOmegaTidalDt(ImKnm2_tidal, m_Star2);                                                                          // change in spin from star2
                                
                // limit change in stellar and orbital properties from tides to a maximum fraction of the current value
                double fraction_tidal_change = 1.0;
                fraction_tidal_change = std::min(fraction_tidal_change, std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * OrbitalAngularVelocity() / (DOmega1Dt_tidal * p_Dt * MYR_TO_YEAR)));
                fraction_tidal_change = std::min(fraction_tidal_change, std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * OrbitalAngularVelocity() / (DOmega2Dt_tidal * p_Dt * MYR_TO_YEAR)));
                fraction_tidal_change = std::min(fraction_tidal_change, std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * m_SemiMajorAxis / ((DSemiMajorAxis1Dt_tidal + DSemiMajorAxis2Dt_tidal) * p_Dt * MYR_TO_YEAR)));
                fraction_tidal_change = std::min(fraction_tidal_change, std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * m_Eccentricity / ((DEccentricity1Dt_tidal + DEccentricity2Dt_tidal) * p_Dt * MYR_TO_YEAR)));
               
                m_Star1->SetOmega(m_Star1->Omega() + fraction_tidal_change * (DOmega1Dt_tidal * p_Dt * MYR_TO_YEAR));                                                    // evolve star 1 spin
                m_Star2->SetOmega(m_Star2->Omega() + fraction_tidal_change * (DOmega2Dt_tidal * p_Dt * MYR_TO_YEAR));                                                    // evolve star 2 spin
                m_SemiMajorAxis          = m_SemiMajorAxis + fraction_tidal_change * ((DSemiMajorAxis1Dt_tidal + DSemiMajorAxis2Dt_tidal) * p_Dt * MYR_TO_YEAR);         // evolve separation
                m_Eccentricity           = m_Eccentricity + fraction_tidal_change * ((DEccentricity1Dt_tidal + DEccentricity2Dt_tidal) * p_Dt * MYR_TO_YEAR);            // evolve eccentricity
                
                m_CircularizationTimescale  = - m_Eccentricity /  (DEccentricity1Dt_tidal + DEccentricity2Dt_tidal) * YEAR_TO_MYR;                                       // Circularization timescale in Myr (for output files)
                m_CircularizationTimescale  =   (std::isnan(m_CircularizationTimescale) || std::isinf(m_CircularizationTimescale))? 0.0 : m_CircularizationTimescale;    // check for NaN or Inf for circular binaries
                
                m_SynchronizationTimescale1 = - (m_Star1->Omega() - omega) / DOmega1Dt_tidal * YEAR_TO_MYR;                                                              // Synchronization timescale for Star1 in Myr (for output files)
                m_SynchronizationTimescale1 =   (std::isnan(m_SynchronizationTimescale1) || std::isinf(m_SynchronizationTimescale1))? 0.0 : m_SynchronizationTimescale1; // check for NaN or Inf for synchronized binaries
                
                m_SynchronizationTimescale2 = - (m_Star2->Omega() - omega) / DOmega2Dt_tidal * YEAR_TO_MYR;                                                              // Synchronization timescale for Star2 in Myr (for output files)
                m_SynchronizationTimescale2 =   (std::isnan(m_SynchronizationTimescale2) || std::isinf(m_SynchronizationTimescale2))? 0.0 : m_SynchronizationTimescale2; // check for NaN or Inf for synchronized binaries

                m_TotalAngularMomentum   = CalculateAngularMomentum();                                                                                                   // re-calculate angular momenta
                m_OrbitalAngularMomentum = CalculateOrbitalAngularMomentum(m_Star1->Mass(), m_Star2->Mass(), m_SemiMajorAxis, m_Eccentricity);

            } break;

            default:
                // the only way this can happen is if someone added a TIDES_PRESCRIPTION
                // and it isn't accounted for in this code.  We should not default here, with or without a warning.
                // We are here because the user chose a prescription this code doesn't account for, and that should
                // be flagged as an error and result in termination of the evolution of the binary.
                // The correct fix for this is to add code for the missing prescription or, if the missing
                // prescription is superfluous, remove it from the option.

                THROW_ERROR(ERROR::UNKNOWN_TIDES_PRESCRIPTION);                                                                 // throw error
        }
    }
}


/*
 * Root solver to determine rotational frequency after synchronisation for tides
 *
 * Uses boost::math::tools::bracket_and_solve_root()
 *
 *
 * double OmegaAfterSynchronisation(const double p_M1, const double p_M2, const double p_I1, const double p_I2, const double p_Omega)
 *
 * @param   [IN]    p_M1                        Mass of star 1
 * @param   [IN]    p_M2                        Mass of star 2
 * @param   [IN]    p_I1                        Moment of inertia of star 1
 * @param   [IN]    p_I2                        Moment of inertia of star 1
 * @param   [IN]    p_Ltot                      Total angular momentum for binary
 * @param   [IN]    p_Guess                     Initial guess for value of root
 * @return                                      Root found: will be -1.0 if no acceptable real root found
 */
double BaseBinaryStar::OmegaAfterSynchronisation(const double p_M1, const double p_M2, const double p_I1, const double p_I2, const double p_Ltot, const double p_Guess) {
    
    const boost::uintmax_t maxit = TIDES_OMEGA_MAX_ITERATIONS;                                          // maximum iterations for root finder
    boost::uintmax_t it          = maxit;                                                               // initially max iterations, but updated with actual count

    // define functor
    // function: (I_1 + I_2) Omega + L(Omega) - p_Ltot = 0
    //    where L(Omega) = b*Omega(-1/3)
    double a = p_I1 + p_I2;                                                                             // I_1 + I_2
    double b = PPOW(G_AU_Msol_yr, 2.0 / 3.0) * p_M1 * p_M2 / std::cbrt(p_M1 + p_M2);
    double c = -p_Ltot;

    auto func = [a, b, c](double x) -> double { return (a * x) + (b / std::cbrt(x)) + c; };             // functor

    // find root
    // we use an iterative algorithm to find the root here:
    //    - if the root finder throws an exception, we stop and return a negative value for the root (indicating no root found)
    //    - if the root finder reaches the maximum number of (internal) iterations, we stop and return a negative value for the root (indicating no root found)
    //    - if the root finder returns a solution, we check that func(solution) = 0.0 +/ ROOT_ABS_TOLERANCE
    //       - if the solution is acceptable, we stop and return the solution
    //       - if the solution is not acceptable, we reduce the search step size and try again
    //       - if we reach the maximum number of search step reduction iterations, or the search step factor reduces to 1.0 (so search step size = 0.0),
    //         we stop and return a negative value for the root (indicating no root found)

    double factorFrac = TIDES_OMEGA_SEARCH_FACTOR_FRAC;                                                 // search step size factor fractional part
    double factor     = 1.0 + factorFrac;                                                               // factor to determine search step size (size = guess * factor)

    std::pair<double, double> root(-1.0, -1.0);                                                         // initialise root - default return
    std::size_t tries = 0;                                                                              // number of tries
    bool done         = false;                                                                          // finished (found root or exceed maximum tries)?
    while (!done) {                                                                                     // while no acceptable root found

        bool isRising = func(p_Guess) >= func(p_Guess * factor) ? false : true;                         // gradient direction from guess to upper search increment
        
        // run the root finder
        // regardless of any exceptions or errors, display any problems as a warning, then
        // check if the root returned is within tolerance - so even if the root finder
        // bumped up against the maximum iterations, or couldn't bracket the root, use
        // whatever value it ended with and check if it's good enough for us - not finding
        // an acceptable root should be the exception rather than the rule, so this strategy
        // shouldn't cause undue performance issues.
        try {
            root = boost::math::tools::bracket_and_solve_root(func, p_Guess, factor, isRising, utils::BracketTolerance, it); // find root
            // root finder returned without raising an exception
            if (it >= maxit) { SHOW_WARN(ERROR::TOO_MANY_OMEGA_ITERATIONS); }                           // too many root finder iterations
        }
        catch(std::exception& e) {                                                                      // catch generic boost root finding error
            // root finder exception
            // could be too many iterations, or unable to bracket root - it may not
            // be a hard error - so no matter what the reason is that we are here,
            // we'll just emit a warning and keep trying
            if (it >= maxit) { SHOW_WARN(ERROR::TOO_MANY_OMEGA_ITERATIONS); }                           // too many root finder iterations
            else             { SHOW_WARN(ERROR::ROOT_FINDER_FAILED, e.what()); }                        // some other problem - show it as a warning
        }

        // we have a solution from the root finder - it may not be an acceptable solution
        // so we check if it is within our preferred tolerance
        if (fabs(func(root.first + (root.second - root.first) / 2.0)) <= ROOT_ABS_TOLERANCE) {          // solution within tolerance?
            done = true;                                                                                // yes - we're done
        }
        else if (fabs(func(root.first)) <= ROOT_ABS_TOLERANCE) {                                        // solution within tolerance at endpoint 1?
            root.second=root.first;
            done = true;                                                                                // yes - we're done
        }
        else if (fabs(func(root.second)) <= ROOT_ABS_TOLERANCE) {                                       // solution within tolerance at endpoint 2?
            root.first=root.second;
            done = true;                                                                                // yes - we're done
        }
        else {                                                                                          // no - try again
            // we don't have an acceptable solution - reduce search step size and try again
            factorFrac /= 10.0;                                                                         // reduce fractional part of factor
            factor      = 1.0 + factorFrac;                                                             // new search step size
            tries++;                                                                                    // increment number of tries
            if (tries > TIDES_OMEGA_MAX_TRIES || fabs(factor - 1.0) <= ROOT_ABS_TOLERANCE) {            // too many tries, or step size 0.0?
                // we've tried as much as we can - fail here with -ve return value
                root.first  = -1.0;                                                                     // yes - set error return
                root.second = -1.0;
                SHOW_WARN(ERROR::TOO_MANY_OMEGA_TRIES);                                                 // show warning
                done = true;                                                                            // we're done
            }
        }
    }

    return root.first + (root.second - root.first) / 2.0;                                               // midway between brackets (could return brackets...)
}


/*
 * Calculate and emit gravitational radiation.
 *
 * This function uses Peters 1964 to approximate the effects of GW emission with two steps:
 * - Calculate the change in semi-major axis (m_SemiMajorAxis) per time given by eq 5.6.
 * - Calculate the change in eccentricity (m_Eccentricity) per time given by eq 5.7.
 * 
 * m_DaDtGW and m_DeDtGW are updated so that they can be used to calculate the timestep dynamically.
 * 
 *
 * void CalculateGravitationalRadiation()
 */
void BaseBinaryStar::CalculateGravitationalRadiation() {

    // Useful values
    double eccentricitySquared = m_Eccentricity * m_Eccentricity;
    double oneMinusESq         = 1.0 - eccentricitySquared;
    double oneMinusESq_5       = oneMinusESq * oneMinusESq * oneMinusESq * oneMinusESq * oneMinusESq;
    double G_AU_Msol_yr_3      = G_AU_Msol_yr * G_AU_Msol_yr * G_AU_Msol_yr;
    double C_AU_Yr_5           = C_AU_yr * C_AU_yr * C_AU_yr * C_AU_yr * C_AU_yr;
    double m_SemiMajorAxis_3   = m_SemiMajorAxis * m_SemiMajorAxis * m_SemiMajorAxis;
    double massAndGAndCTerm    = G_AU_Msol_yr_3 * m_Star1->Mass() * m_Star2->Mass() * (m_Star1->Mass() + m_Star2->Mass()) / C_AU_Yr_5;              // G^3 * m1 * m2(m1 + m2) / c^5 in units of Msol, AU and yr

    // Approximate rate of change in semimajor axis
    double numeratorA   = -64.0 * massAndGAndCTerm;
    double denominatorA = 5.0 * m_SemiMajorAxis_3 * std::sqrt(oneMinusESq_5 * oneMinusESq * oneMinusESq);
    m_DaDtGW            = (numeratorA / denominatorA) * (1.0 + (73.0 / 24.0) * eccentricitySquared + (37.0 / 96.0) * eccentricitySquared * eccentricitySquared) * MYR_TO_YEAR;  // units of AU Myr^-1

    // Approximate rate of change in eccentricity
    double numeratorE   = -304.0 * m_Eccentricity * massAndGAndCTerm;
    double denominatorE = 15.0 * m_SemiMajorAxis_3 * m_SemiMajorAxis * std::sqrt(oneMinusESq_5);
    m_DeDtGW            = (numeratorE / denominatorE) * (1.0 + (121.0 / 304.0) * eccentricitySquared) * YEAR_TO_MYR;                                // units of Myr^-1
}


/*
 * Emit a GW based on the effects calculated by BaseBinaryStar::CalculateGravitationalRadiation().
 * 
 * This function updates the semi-major axis, eccentricity, and previous eccentricity values
 * (m_SemiMajorAxis, m_Eccentricity, m_SemiMajorAxisPrev, and m_EccentricityPrev) as a result of emitting GWs.
 * 
 *
 * void EmitGravitationalRadiation(const double p_Dt)
 *
 * @param   [IN]    p_Dt                        timestep in Myr
 */
void BaseBinaryStar::EmitGravitationalWave(const double p_Dt) {

    // Update semimajor axis
    double aNew     = m_SemiMajorAxis + (m_DaDtGW * p_Dt);
    m_SemiMajorAxis = aNew < 0.0 ? 1.0E-20 : aNew;  // if <0, set to arbitrarily small number

    // Update the eccentricity
    m_Eccentricity += m_DeDtGW * p_Dt;

    // Save values as previous timestep	
    m_SemiMajorAxisPrev = m_SemiMajorAxis;	
    m_EccentricityPrev  = m_Eccentricity;
}


/* 
 * Choose a timestep based on the parameters of the binary.
 *
 * Returns a timestep based on the minimal timesteps of the component stars, 
 * adjusted if relevant by the orbital evolution due to GW radiation
 * 
 *
 * double ChooseTimestep(const double p_Multiplier)
 * 
 * @param   [IN]    p_Factor                    factor applied to timestep (in addition to multipliers)
 * @return                                      new timestep in Myr
 */
double BaseBinaryStar::ChooseTimestep(const double p_Factor) {

    double dt1 = m_Star1->CalculateTimestep() * OPTIONS->TimestepMultipliers(static_cast<int>(m_Star1->StellarType()));
    double dt2 = m_Star2->CalculateTimestep() * OPTIONS->TimestepMultipliers(static_cast<int>(m_Star2->StellarType()));

    double dt  = std::min(dt1, dt2);                                                        // dt = smaller of timesteps required by individual stars

    if (!IsUnbound()) {                                                                     // check that binary is bound

        // halve the time step if approaching RL overflow (but not if it's already very close to overflow)
        double radiusToRL1=StarToRocheLobeRadiusRatio1();
        double radiusToRL2=StarToRocheLobeRadiusRatio2();
        if ((utils::Compare(radiusToRL1 * (1.0 + 2.0 * OPTIONS->RadialChangeFraction()), 1.0) >= 0 && utils::Compare(radiusToRL1 * (1.0 + 0.5 * OPTIONS->RadialChangeFraction()), 1.0) <= 0) ||
            (utils::Compare(radiusToRL2 * (1.0 + 2.0 * OPTIONS->RadialChangeFraction()), 1.0) >= 0 && utils::Compare(radiusToRL2 * (1.0 + 0.5 * OPTIONS->RadialChangeFraction()), 1.0) <= 0))
            dt /= 2.0;
        
        // limit time step for stars losing mass on nuclear timescale
        if (utils::Compare(radiusToRL1 * (1.0 + 0.5 * OPTIONS->RadialChangeFraction()), 1.0) > 0)
            dt = std::min(dt, 0.5 * OPTIONS->RadialChangeFraction() * m_Star1->CalculateRadialExpansionTimescaleDuringMassTransfer());
        if (utils::Compare(radiusToRL2 * (1.0 + 0.5 * OPTIONS->RadialChangeFraction()), 1.0) > 0)
            dt = std::min(dt, 0.5 * OPTIONS->RadialChangeFraction() * m_Star2->CalculateRadialExpansionTimescaleDuringMassTransfer());
        
        if (OPTIONS->EmitGravitationalRadiation()) {                                        // emitting GWs?
            dt = std::min(dt, -1.0E-2 * m_SemiMajorAxis / m_DaDtGW);                        // yes - reduce timestep if necessary to ensure that the orbital separation does not change by more than ~1% per timestep due to GW emission
        }

        double mDotAblation = CalculateAblationMassLossRate();              

        if (mDotAblation > 0.0) {                                                           // ablation mass loss rate > 0?

            BinaryConstituentStar* companion;

            if (m_Star1->IsOneOf({ STELLAR_TYPE::NEUTRON_STAR })) {
                companion = m_Star2;
            }
            else {
                companion = m_Star1;
            }

            dt = std::min(
                dt,
                (1.0E-2 * companion->Mass() / mDotAblation) * YEAR_TO_MYR                    // reduce timestep if necessary to ensure that the companion star does not lose more than ~1% of its mass per timestep due to ablation
            );
        }
        
        if (OPTIONS->TidesPrescription() == TIDES_PRESCRIPTION::KAPIL2026) {                // tides prescription = KAPIL2026
                                                                                            // yes - need to adjust dt     
            double omega                  = OrbitalAngularVelocity();
            
            DBL_DBL_DBL_DBL ImKnm1_tidal                = m_Star1->CalculateImKnmTidal(omega, m_SemiMajorAxis, m_Star2->Mass());
            DBL_DBL_DBL_DBL ImKnm2_tidal                = m_Star2->CalculateImKnmTidal(omega, m_SemiMajorAxis, m_Star1->Mass());

            double DSemiMajorAxis1Dt_tidal = CalculateDSemiMajorAxisTidalDt(ImKnm1_tidal, m_Star1);
            double DSemiMajorAxis2Dt_tidal = CalculateDSemiMajorAxisTidalDt(ImKnm2_tidal, m_Star2);

            double DEccentricity1Dt_tidal  = CalculateDEccentricityTidalDt(ImKnm1_tidal, m_Star1);
            double DEccentricity2Dt_tidal  = CalculateDEccentricityTidalDt(ImKnm2_tidal, m_Star2);
                                                        
            double DOmega1Dt_tidal        = CalculateDOmegaTidalDt(ImKnm1_tidal, m_Star1);
            double DOmega2Dt_tidal        = CalculateDOmegaTidalDt(ImKnm2_tidal, m_Star2);
                                                                    
            // Ensure that the change in orbital and spin properties due to tides in a single timestep is constrained (to 1 percent by default)
            // Limit the spin evolution of each star based on the orbital frequency rather than its spin frequency, since tides should not cause major problems until synchronization. 
            double Dt_SemiMajorAxis1Tidal = utils::Compare(DSemiMajorAxis1Dt_tidal, 0.0) == 0 ? dt : std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * m_SemiMajorAxis / DSemiMajorAxis1Dt_tidal) * YEAR_TO_MYR;
            double Dt_SemiMajorAxis2Tidal = utils::Compare(DSemiMajorAxis2Dt_tidal, 0.0) == 0 ? dt : std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * m_SemiMajorAxis / DSemiMajorAxis2Dt_tidal) * YEAR_TO_MYR;
            double Dt_SemiMajorAxisTidal  = std::min(Dt_SemiMajorAxis1Tidal, Dt_SemiMajorAxis2Tidal);

            double Dt_Eccentricity1Tidal  = utils::Compare(DEccentricity1Dt_tidal, 0.0) == 0 ? dt : std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * m_Eccentricity / DEccentricity1Dt_tidal) * YEAR_TO_MYR;
            double Dt_Eccentricity2Tidal  = utils::Compare(DEccentricity2Dt_tidal, 0.0) == 0 ? dt : std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * m_Eccentricity / DEccentricity2Dt_tidal) * YEAR_TO_MYR;
            double Dt_EccentricityTidal   = std::min(Dt_Eccentricity1Tidal, Dt_Eccentricity2Tidal);

            double Dt_Omega1Tidal         = utils::Compare(DOmega1Dt_tidal, 0.0) == 0 ? dt : std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * omega / DOmega1Dt_tidal) * YEAR_TO_MYR;
            double Dt_Omega2Tidal         = utils::Compare(DOmega2Dt_tidal, 0.0) == 0 ? dt : std::abs(TIDES_MAXIMUM_ORBITAL_CHANGE_FRAC * omega / DOmega2Dt_tidal) * YEAR_TO_MYR;
            double Dt_OmegaTidal          = std::min(Dt_Omega1Tidal, Dt_Omega2Tidal);
            
            dt = std::min(dt, std::min(Dt_SemiMajorAxisTidal, std::min(Dt_EccentricityTidal, Dt_OmegaTidal)));
        }
    }

    dt *= OPTIONS->TimestepMultiplier() * p_Factor;
    dt = std::max(std::round(dt / TIMESTEP_QUANTUM) * TIMESTEP_QUANTUM, TIDES_MINIMUM_FRACTIONAL_NUCLEAR_TIME * NUCLEAR_MINIMUM_TIMESTEP); // quantised and not less than minimum

    if (m_ActiveCircumbinaryDisk.active) {
        dt = std::min(dt, m_ActiveCircumbinaryDisk.remainingLifetimeYears * YEAR_TO_MYR);
        if (utils::Compare(m_ActiveCircumbinaryDisk.supplyRateMsolPerYear, 0.0) > 0) {
            const double binaryMassMsol = m_Star1->Mass() + m_Star2->Mass();
            dt = std::min(dt, CBD_MAXIMUM_SUPPLIED_MASS_FRACTION_PER_TIMESTEP * binaryMassMsol /
                                   m_ActiveCircumbinaryDisk.supplyRateMsolPerYear * YEAR_TO_MYR);
        }
    }

    return dt;
}


/*
 * Evaluate the binary system
 *
 *    - calculate any mass transfer
 *    - calculate mass loss due to winds
 *    - resolve any Common Envelope Event
 *    - resolve any Supernova Event
 *    - resolve mass changes - apply mass loss and mass transfer
 *    - resolve tidal interactions
 *    - calculate total energy and angular momentum after mass changes
 *    - update pulsar parameters
 *
 * 
 * void EvaluateBinary(const double p_Dt)
 *
 * @param   [in]        p_Dt                    Timestep (in Myr)
 */
void BaseBinaryStar::EvaluateBinary(const double p_Dt) {

    // Finite-duration CBD evolution is applied before ordinary mass-transfer
    // checks in each timestep.  This lets a disk-driven orbital change affect
    // whether ordinary COMPAS event checks, such as RLOF/SN handling, occur in
    // that timestep.
    if (m_ActiveCircumbinaryDisk.active && !m_RestartTimestepAfterImmediateEvent) {
        EvolveActiveCircumbinaryDiskOneTimestep(p_Dt);

        if (m_RestartTimestepAfterImmediateEvent) return;

        m_SemiMajorAxisPrev = m_SemiMajorAxis;
        m_EccentricityPrev  = m_Eccentricity;
    }

    CalculateMassTransfer(p_Dt);                                                                                        // calculate mass transfer if necessary

    (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::POST_MT);                                                 // print (log) detailed output

    CalculateWindsMassLoss(p_Dt);                                                                                       // calculate mass loss dues to winds

    (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::POST_WINDS);                                              // print (log) detailed output

    CalculateAblationMassLoss(p_Dt);                                                                                    // calculate mass loss dues to ablation      

    (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::POST_ABLATION);                                            // print (log) detailed output

    if ((m_CEDetails.CEEnow || StellarMerger()) &&                                                                      // CEE or merger?
        !(OPTIONS->CHEMode() != CHE_MODE::NONE && HasTwoOf({STELLAR_TYPE::CHEMICALLY_HOMOGENEOUS}))
        && !HasOneOf({STELLAR_TYPE::MASSLESS_REMNANT}) ) {                                                              // yes - avoid CEE if CH+CH or one star is a massless remnant

        ResolveCommonEnvelopeEvent();                                                                                   // resolve CEE - immediate event
        (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::POST_CEE);                                           // print (log) detailed output
    }
    else if (m_Star1->IsSNevent() || m_Star2->IsSNevent()) {
        const SN_EVENT supernovaEvents =                                                                                // stash current SN types before EvaluateSupernovae() clears them
            (m_Star1->IsSNevent() ? m_Star1->SN_Type() : SN_EVENT::NONE) |
            (m_Star2->IsSNevent() ? m_Star2->SN_Type() : SN_EVENT::NONE);
        EvaluateSupernovae();                                                                                           // evaluate supernovae (both stars) - immediate event
        (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::POST_SN);                                             // print (log) detailed output
        if (HasOneOf({ STELLAR_TYPE::NEUTRON_STAR })) {
            (void)PrintPulsarEvolutionParameters(BSE_PULSAR_RECORD_TYPE::POST_SN);                                      // print (log) pulsar evolution parameters 
        }
        if (m_ActiveCircumbinaryDisk.active &&                                                                           // a live CBD survives non-disrupting bound events such as AIC
            (CircumbinaryDisk::SupernovaEventsDisruptDisk(supernovaEvents) || IsUnbound())) {
            FinaliseActiveCircumbinaryDisk();                                                                           // finalise and log the truncated CBD
        }
    }
    else {
        ResolveMassChanges();                                                                                           // apply mass loss and mass transfer as necessary
        (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::POST_MASS_RESOLUTION);                                // print (log) detailed output

        if (HasStarsTouching()) {                                                                                       // if stars emerged from mass transfer as touching, it's a merger
            m_Flags.stellarMerger = true;
		
            // Set Roche lobe flags for both stars so that they show correct RLOF status
            m_Star1->SetRocheLobeFlags(m_CEDetails.CEEnow, m_SemiMajorAxis, m_Eccentricity);                            // set Roche lobe flags for star1
            m_Star2->SetRocheLobeFlags(m_CEDetails.CEEnow, m_SemiMajorAxis, m_Eccentricity);                            // set Roche lobe flags for star2
            (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::POST_MASS_RESOLUTION_MERGER);                     // print (log) detailed output
        }
    }

    if (!StellarMerger() || (HasOneOf({ STELLAR_TYPE::MASSLESS_REMNANT }) && OPTIONS->EvolveMainSequenceMergers())) {   // check stellar merger or evolving MS mergers
                                                                                                                        // continue evolution
        if ((m_Star1->IsSNevent() || m_Star2->IsSNevent())) {
            const SN_EVENT supernovaEvents =                                                                            // stash current SN types before EvaluateSupernovae() clears them
                (m_Star1->IsSNevent() ? m_Star1->SN_Type() : SN_EVENT::NONE) |
                (m_Star2->IsSNevent() ? m_Star2->SN_Type() : SN_EVENT::NONE);
            EvaluateSupernovae();                                                                                       // evaluate supernovae (both stars) if mass changes are responsible for a supernova
            (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::POST_SN);                                         // print (log) detailed output
            if (HasOneOf({ STELLAR_TYPE::NEUTRON_STAR })) {
                (void)PrintPulsarEvolutionParameters(BSE_PULSAR_RECORD_TYPE::POST_SN);                                  // print (log) pulsar evolution parameters 
            }
            if (m_ActiveCircumbinaryDisk.active &&                                                                       // a live CBD survives non-disrupting bound events such as AIC
                (CircumbinaryDisk::SupernovaEventsDisruptDisk(supernovaEvents) || IsUnbound())) {
                FinaliseActiveCircumbinaryDisk();                                                                       // finalise and log the truncated CBD
            }
        }

        if (!m_RestartTimestepAfterImmediateEvent) {                                                                  // if an immediate event ended the timestep, do not process tides/spin with the old timestep
            CalculateEnergyAndAngularMomentum();                                                                        // perform energy and angular momentum calculations
            ProcessTides(p_Dt);                                                                                         // process tides if required
            // assign new values to "previous" values, for following timestep
            m_EccentricityPrev  = m_Eccentricity;
            m_SemiMajorAxisPrev = m_SemiMajorAxis;

            m_Star1->UpdateMagneticFieldAndSpin(m_CEDetails.CEEnow, m_Dt * MYR_TO_YEAR * SECONDS_IN_YEAR, EPSILON_PULSAR);  // update pulsar parameters for star1
            m_Star2->UpdateMagneticFieldAndSpin(m_CEDetails.CEEnow, m_Dt * MYR_TO_YEAR * SECONDS_IN_YEAR, EPSILON_PULSAR);  // update pulsar parameters for star2
        }
    }
}


/*
 * Set parameters required before evolving one timestep - modify binary attributes
 *
 *
 * void EvolveOneTimestepPreamble(const double p_Dt)
 *
 * @param   [IN]    p_Dt                        Timestep
 */
void BaseBinaryStar::EvolveOneTimestepPreamble(const double p_Dt) {

    if (p_Dt > 0.0) {           // if dt > 0    (don't use utils::Compare() here)
        m_TimePrev = m_Time;    // Remember current simulation time
        m_Time    += p_Dt;      // Advance physical simulation time
        m_Dt       = p_Dt;      // Set timestep
    }
}


/*
 * Evolve the constituent stars of the binary a single timestep - timestep is provided.
 * Each individual star is aged for the same timestep
 *
 * See AgeOneTimestep() documentation in Star.cpp for details
 *
 * We catch any exceptions thrown by the SSE code here, set the binary error value as
 * necessary, and return the error value to the caller.  We don't rethrow exceptions
 * here - we expect th ecaller to examine the error return and do whatever is required
 * to manage any errors.
 * 
 *
 * ERROR EvolveOneTimestep(const double p_Dt, const int p_LogFileId)
 *
 * @param   [IN]    p_Dt                        The suggested timestep to evolve
 * @return                                      Error value
 */
ERROR BaseBinaryStar::EvolveOneTimestep(const double p_Dt) {

    EvolveOneTimestepPreamble(p_Dt);

    try {    

        m_Star1->AgeOneTimestep(p_Dt, true);                                            // Age the primary one timestep and switch to the new stellar type if necessary
        m_Star2->AgeOneTimestep(p_Dt, true);                                            // Age the secondary one timestep and switch to the new stellar type if necessary
    }

    // if we catch an error here it happened during the SSE evolution of one of the
    // constituent stars.  The error may have been displayed to the user already, but
    // the binary error value (m_Error) will not have been set - we set it here so we
    // know an error has occurred.

    catch (const std::runtime_error& e) {                                               // catch runtime exceptions
        // anything we catch here should not already have been displayed to the user,
        // so set and display the error (do not rethrow the error)
        if (std::string(e.what()) == "FPE") m_Error = ERROR::FLOATING_POINT_ERROR;      // set error value - floating-point error
        else                                m_Error = ERROR::ERROR;                     // set error value - unspecified error
        SHOW_ERROR(m_Error);                                                            // display the error
    }
    catch (int e) {                                                                     // catch errors thrown
        // anything we catch here should already have been displayed to the user,
        // so just set the error (do not rethrow the error)
        if (e != static_cast<int>(ERROR::NONE)) m_Error = static_cast<ERROR>(e);        // set error value - specified errpr
        else                                    m_Error = ERROR::ERROR;                 // set error value - unspecified error
    }
    catch (...) {                                                                       // catchall
        // anything we catch here should not already have been displayed to the user,
        // so set and display the error (do not rethrow the error)
        m_Error = ERROR::ERROR;                                                         // set error value - unspecified error
        SHOW_ERROR(m_Error);                                                            // unspecified error
    }

    return m_Error;
}


/*
 * Evolve the binary up to the maximum evolution time (and number of steps)
 *
 * The functional return is the status of the evolution (will indicate why the evolution stopped, and if an error occurred)
 *
 * JR: todo: flesh-out this documentation
 *
 *
 * EVOLUTION_STATUS Evolve()
 *
 * @return                                      Status of the evolution (EVOLUTION_STATUS)
 */
EVOLUTION_STATUS BaseBinaryStar::Evolve() {

    ERROR error = ERROR::NONE;

    EVOLUTION_STATUS evolutionStatus = EVOLUTION_STATUS::CONTINUE;

    try {

        if (HasStarsTouching()) {                                                                                                       // check if stars are touching
            if (m_Star1->IsOneOf(MAIN_SEQUENCE) && m_Star2->IsOneOf(MAIN_SEQUENCE) && OPTIONS->EvolveMainSequenceMergers())             // yes - both MS and evolving MS merger products?
                ResolveMainSequenceMerger();                                                                                            // yes - handle main sequence mergers gracefully; no need to change evolution status
            else {
                m_Flags.stellarMerger        = true;
                m_Flags.stellarMergerAtBirth = true;
                evolutionStatus              = EVOLUTION_STATUS::STELLAR_MERGER_AT_BIRTH;                                               // binary components are touching - merger at birth
            }
        }

        (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::INITIAL_STATE);                                                       // print (log) detailed output: this is the initial state of the binary

        if (OPTIONS->PopulationDataPrinting()) {
            SAY("\nGenerating a new binary - " << m_Id);
            SAY("Binary has masses " << m_Star1->Mass() << " & " << m_Star2->Mass() << " Msol");
            SAY("Binary has initial semiMajorAxis " << m_SemiMajorAxis << " AU");
            SAY("RandomSeed " << m_RandomSeed);
        }

        if (evolutionStatus == EVOLUTION_STATUS::CONTINUE) {                                                                            // continue evolution

            // if the user provided timestep values, get them now
            bool usingProvidedTimesteps = false;                                                                                        // using user-provided timesteps?
            DBL_VECTOR timesteps;
            if (!OPTIONS->TimestepsFileName().empty()) {                                                                                // have timesteps filename?
                                                                                                                                        // yes
                std::tie(error, timesteps) = utils::ReadTimesteps(OPTIONS->TimestepsFileName());                                        // read timesteps from file
                if (error != ERROR::NONE) {                                                                                             // ok?
                    THROW_ERROR(error, ERR_MSG(ERROR::NO_TIMESTEPS_READ));                                                              // no - throw error - this is not what the user asked for
                }
                else usingProvidedTimesteps = true;                                                                                     // have user-provided timesteps
            }

            // evolve the current binary up to the maximum evolution time (and number of steps)

            double dt;                                                                                                                  // timestep
            if (usingProvidedTimesteps) {                                                                                               // user-provided timesteps?
                // get new timestep
                //   - don't quantise
                //   - don't apply timestep multiplier
                // (we assume user wants the timesteps in the file)
                // 
                // Open question: should we clamp this to NUCLEAR_MINIMUM_TIMESTEP?
                dt = timesteps[0];
            }
            else {                                                                                                                      // no - not using user-provided timesteps
                // if user selects to emit GWs, calculate the effects of radiation
                //     - note that this is placed before the call to ChooseTimestep() because when
                //       emitting GWs the timestep is a function of gravitational radiation
                if (OPTIONS->EmitGravitationalRadiation()) {
                    CalculateGravitationalRadiation();
                }

                // we want the first timestep to be small - calculate timestep and divide by 1000.0
                dt = ChooseTimestep(0.001);                                                                                             // calculate timestep - make first step small
            }

            unsigned long int stepNum = 1; 

            while (evolutionStatus == EVOLUTION_STATUS::CONTINUE) {                                                                     // perform binary evolution - iterate over timesteps until told to stop

                if (OPTIONS->EmitGravitationalRadiation()) EmitGravitationalWave(dt);                                                   // emit gravitational wave if required

                if (OPTIONS->RLOFPrinting()) StashRLOFProperties(MT_TIMING::PRE_MT);                                                    // stash RLOF properties immediately pre-Mass Transfer if required

                EvaluateBinary(dt);                                                                                                     // evaluate the binary at this timestep

                (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::POST_BINARY_TIMESTEP);                                        // print (log) detailed output
                
                (void)PrintRLOFParameters();                                                                                            // print (log) RLOF parameters

                // check for reasons to not continue evolution
                if (StellarMerger() && !HasOneOf({ STELLAR_TYPE::MASSLESS_REMNANT })) {                                                 // have stars merged without merger already being resolved?
                    if (m_Star1->IsOneOf(MAIN_SEQUENCE) && m_Star2->IsOneOf(MAIN_SEQUENCE) && OPTIONS->EvolveMainSequenceMergers())     // yes - both MS and evolving MS merger products?
                        ResolveMainSequenceMerger();                                                                                    // yes - handle main sequence mergers gracefully; no need to change evolution status
                    else {                                                                                                              // no - for now, log the merger and stop evolution
                        // log the merger to the switchlog file
                        // eventually, will want to implement a more careful prescription for the merger product,
                        // perhaps allowing further evolution of the merger product
                        (void)LogMergerToSwitchLog();                                                                                   // log merger
                        if (m_ActiveCircumbinaryDisk.active) FinaliseActiveCircumbinaryDisk();
                        evolutionStatus = EVOLUTION_STATUS::STELLAR_MERGER;                                                             // stop evolution
                    }
                }
                else if (HasStarsTouching()) {                                                                                          // binary components touching? (should usually be avoided as MT or CE or merger should happen prior to this)
                    if (m_ActiveCircumbinaryDisk.active) FinaliseActiveCircumbinaryDisk();
                    evolutionStatus = EVOLUTION_STATUS::STARS_TOUCHING;                                                                 // yes - stop evolution
                }
                else if (IsUnbound()) {                                                                                                 // binary is unbound?
                    m_Flags.mergesInHubbleTime = false;                                                                                 // yes - won't merge in a Hubble time

                    if (m_ActiveCircumbinaryDisk.active) {                                                                              // unbound binaries cannot retain an active CBD
                        FinaliseActiveCircumbinaryDisk();                                                                               // finalise and log the truncated CBD
                    }

                    if (IsDCO()) {                                                                                                      // DCO (has two COs)?
                        if (m_DCOFormationTime == DEFAULT_INITIAL_DOUBLE_VALUE) {                                                       // DCO not yet evaluated
                            m_DCOFormationTime = m_Time;                                                                                // set the DCO formation time
                        }
                    }

                    if (!OPTIONS->EvolveUnboundSystems() || IsDCO()) {                                                                  // should we evolve unbound systems?
                        evolutionStatus = EVOLUTION_STATUS::UNBOUND;                                                                    // no - stop evolution
                    }
                }

                if (evolutionStatus == EVOLUTION_STATUS::CONTINUE) {                                                                    // continue evolution?
                                                                                                                                        // yes
                    if (HasOneOf({ STELLAR_TYPE::NEUTRON_STAR })) {
                        (void)PrintPulsarEvolutionParameters(BSE_PULSAR_RECORD_TYPE::POST_BINARY_TIMESTEP);                                 // print (log) pulsar evolution parameters 
                    }
                        
                    // DCO formation is not, by itself, a CBD-disrupting event.  A bound DCO produced by a
                    // non-disrupting event (currently AIC) keeps the same disk, so defer DCO coalescence
                    // bookkeeping and the usual DCO stopping condition until the CBD has drained.
                    if (IsDCO() && !IsUnbound() && !m_ActiveCircumbinaryDisk.active) {                                                   // bound DCO with no active CBD?
                        if (m_DCOFormationTime == DEFAULT_INITIAL_DOUBLE_VALUE) {                                                       // DCO not yet evaluated -- to ensure that the coalescence is only resolved once
                            ResolveCoalescence();                                                                                       // yes - resolve coalescence
                            m_DCOFormationTime = m_Time;                                                                                // set the DCO formation time
                        }

                        if (!(OPTIONS->EvolvePulsars() && HasOneOf({ STELLAR_TYPE::NEUTRON_STAR })) &&                                  // evolve pulsar?
                            !(OPTIONS->EvolveDoubleWhiteDwarfs() && IsWDandWD())) {                                                     // no - evolve WDWD?
                            evolutionStatus = EVOLUTION_STATUS::DCO;                                                                    // no - have DCO - stop evolving
                        }
                    }

                    // check whether to continue evolution
                    if (evolutionStatus == EVOLUTION_STATUS::CONTINUE) {                                                                // continue evolution?
                                                                                                                                        // yes
                        // check for other reasons to stop evolution
                        if (IsDCO() &&
                            !m_ActiveCircumbinaryDisk.active &&
                            m_DCOFormationTime != DEFAULT_INITIAL_DOUBLE_VALUE &&
                            m_Time > (m_DCOFormationTime + m_TimeToCoalescence) &&
                            !IsUnbound()) {                                                                                            // evolution time exceeds DCO merger time?
                            evolutionStatus = EVOLUTION_STATUS::DCO_MERGER_TIME;                                                        // yes - stop evolution
                        }
                        else if (m_Time > OPTIONS->MaxEvolutionTime()) {                                                                // evolution time exceeds maximum?
                            evolutionStatus = EVOLUTION_STATUS::TIMES_UP;                                                               // yes - stop evolution
                        }
                        else if (!m_ActiveCircumbinaryDisk.active &&                                                               // allow a live finite-duration CBD to drain before stopping
                                 !OPTIONS->EvolveDoubleWhiteDwarfs() && IsWDandWD()) {                                                  // double WD and their evolution is not enabled?
                            evolutionStatus = EVOLUTION_STATUS::WD_WD;                                                                  // yes - do not evolve double WD systems
                        }
                        else if ((HasOneOf({ STELLAR_TYPE::MASSLESS_REMNANT }) && !OPTIONS->EvolveMainSequenceMergers()) || 
                                IsMRandRemant()) {                                                         // at least one massless remnant and not evolving MS merger products, or is MR + stellar remnant        
                            if (IsMRandNS() && OPTIONS->EvolvePulsars()){                                                               // However, keep evolving if the stellar remnant is a neutron star and we are evolving pulsars
                                evolutionStatus = EVOLUTION_STATUS::CONTINUE;
                            }
                            else{
                                evolutionStatus = EVOLUTION_STATUS::MASSLESS_REMNANT;                                                   // yes - stop evolution
                            }
                        }
                    }
                }

                if (evolutionStatus != EVOLUTION_STATUS::CONTINUE && m_ActiveCircumbinaryDisk.active) {                              // stop evolution with a truncated active CBD?
                    FinaliseActiveCircumbinaryDisk();                                                                                   // yes - finalise and log the CBD before stopping
                }

                if (evolutionStatus == EVOLUTION_STATUS::CONTINUE && m_RestartTimestepAfterImmediateEvent) {                          // immediate event changed the binary: choose a fresh timestep before aging stars
                    m_RestartTimestepAfterImmediateEvent = false;

                    m_Star2->UpdatePreviousTimestepDuration();
                    m_Star1->UpdatePreviousTimestepDuration();

                    if (usingProvidedTimesteps) {
                        if (stepNum >= timesteps.size()) {
                            evolutionStatus = EVOLUTION_STATUS::TIMESTEPS_EXHAUSTED;
                            SHOW_WARN(ERROR::TIMESTEPS_EXHAUSTED);
                        }
                        else {
                            dt = timesteps[stepNum];
                            stepNum++;
                        }
                    }
                    else {
                        if (OPTIONS->EmitGravitationalRadiation()) CalculateGravitationalRadiation();
                        dt = ChooseTimestep();
                    }
                }

                if (evolutionStatus == EVOLUTION_STATUS::CONTINUE) {                                                                    // continue evolution?
                                                                                                                                        // yes
                    (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::PRE_STELLAR_TIMESTEP);                                    // print (log) detailed output

                    error = EvolveOneTimestep(dt);                                                                                      // evolve the binary system one timestep
                    if (error != ERROR::NONE) {                                                                                         // SSE error for either constituent star?
                        evolutionStatus = EVOLUTION_STATUS::SSE_ERROR;                                                                  // yes - stop evolution
                    }
                }

                (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::TIMESTEP_COMPLETED);                                          // print (log) detailed output: this is after all changes made in the timestep

                // check thresholds for system snapshot printing
                // don't use utils::Compare() here - not for time/age

                bool printSysSnapshotRec = false;                                                                                       // so we only print this timestep once
                
                // age threshold
                // we print a record each timestep that either star crosses the threshold from below
                // notes:
                //    (a) the age of individual stars can drop for various reasons (phase change, rejuvenation, winds/mass transfer, etc.),
                //        and if the age of a star drops below an age threshold, we will log another record if that star then ages beyond
                //        the same threshold (so we might log several records for the same star crossing the same threshold if the age of
                //        the star oscillates around the threshold)
                //    (b) we will print multiple records for exceeding the age threshold if the constituent stars exceed the age threshold
                //        at different timesteps (likely)
                for (size_t threshold = 0; threshold < OPTIONS->SystemSnapshotAgeThresholds().size(); threshold++) {                    // for each system snapshot age threshold

                    double thresholdValue = OPTIONS->SystemSnapshotAgeThresholds(threshold);                                            // this threshold value
      
                    // flag need to print (log) system snapshot record
                    // we don't want to print multiple records for the same timestep, so we flag need rather than print here
                    printSysSnapshotRec |= m_SystemSnapshotAgeFlags1[threshold] < 0.0 && m_Star1->Age() >= thresholdValue;              // star1
                    printSysSnapshotRec |= m_SystemSnapshotAgeFlags2[threshold] < 0.0 && m_Star2->Age() >= thresholdValue;              // star2

                    // record the current age of the stars in the threshold flag - this is how we check for re-crossing a threshold
                    // if the age of a star has dropped below the threshold value, we reset the threshold flag for that star
                    // the check will fail if the star hasn't crossed the threshold already, but the flag will be -1.0 anyway
                    m_SystemSnapshotAgeFlags1[threshold] = (m_Star1->Age() < thresholdValue) ? -1.0 : m_Star1->Age();
                    m_SystemSnapshotAgeFlags2[threshold] = (m_Star2->Age() < thresholdValue) ? -1.0 : m_Star2->Age();
                }

                // time threshold
                // we print a record at the first timestep that the simulation time exceeds the time threshold
                for (size_t threshold = 0; threshold < OPTIONS->SystemSnapshotTimeThresholds().size(); threshold++) {                   // for each system snapshot time threshold
                    if (!m_SystemSnapshotTimeFlags[threshold] && Time() >= OPTIONS->SystemSnapshotTimeThresholds(threshold)) {          // need to action?
                        m_SystemSnapshotTimeFlags[threshold] = true;                                                                    // yes, flag action taken
                        printSysSnapshotRec                  = true;                                                                    // flag need to print (log) system snapshot record
                    }
                }

                if (printSysSnapshotRec) (void)PrintSystemSnapshotLog();                                                                // print (log) system snapshot record if necessary

                if (evolutionStatus == EVOLUTION_STATUS::CONTINUE) {                                                                    // continue evolution?
                                                                                                                                        // yes
                    if (stepNum >= OPTIONS->MaxNumberOfTimestepIterations()) evolutionStatus = EVOLUTION_STATUS::STEPS_UP;              // number of timesteps for evolution exceeds maximum
                    else if (evolutionStatus == EVOLUTION_STATUS::CONTINUE && usingProvidedTimesteps && stepNum >= timesteps.size()) {  // using user-provided timesteps and all consumed
                        evolutionStatus = EVOLUTION_STATUS::TIMESTEPS_EXHAUSTED;                                                        // yes - set status
                        SHOW_WARN(ERROR::TIMESTEPS_EXHAUSTED);                                                                          // show warning
                    }

                    if (evolutionStatus == EVOLUTION_STATUS::CONTINUE) {                                                                // continue evolution?
                                                                                                                                        // yes
                        // if user selects to emit GWs, calculate the effects of radiation
                        //   - note that this is placed before the call to ChooseTimestep() because when
                        //     emitting GWs the timestep is a function of gravitational radiation                    
                        if (OPTIONS->EmitGravitationalRadiation()) CalculateGravitationalRadiation();

                        m_Star2->UpdatePreviousTimestepDuration();                                                                      // update stellar property for star2
                        m_Star1->UpdatePreviousTimestepDuration();                                                                      // update stellar property for star1
                
                        if (usingProvidedTimesteps) {                                                                                   // user-provided timesteps?
                            // select a timestep
                            //   - don't quantise
                            //   - don't apply timestep multiplier
                            // (we assume user wants the timesteps in the file)
                            // 
                            // Open question: should we clamp this to NUCLEAR_MINIMUM_TIMESTEP?
                            dt = timesteps[stepNum];
                        }
                        else {                                                                                                          // no - not using user-provided timesteps
                            dt = ChooseTimestep();
                        }

                        stepNum++;                                                                                                      // increment stepNum
                    }
                }
            }

            if (usingProvidedTimesteps && timesteps.size() > stepNum) {                                                                 // all user-defined timesteps consumed?
                evolutionStatus = EVOLUTION_STATUS::TIMESTEPS_NOT_CONSUMED;                                                             // no - set status
                SHOW_WARN(ERROR::TIMESTEPS_NOT_CONSUMED);                                                                               // show warning
            }
        }

        (void)PrintDetailedOutput(m_Id, BSE_DETAILED_RECORD_TYPE::FINAL_STATE);                                                         // print (log) detailed output: this is the final state of the binary

        // if we trapped a floating-point error we set the binary's error value to indicate a
        // floating-point error occurred, but we don't terminate evolution (we can only have
        // floating-point errors trapped here if the user has not activated the floating-point
        // error instrumentation.  i.e --fp-error-mode OFF)
        // Set the error here so that users know that a floating-point error occurred, even though
        // the evolution of the binary was not terminated because an error occurred.

        if (fetestexcept(FE_DIVBYZERO) ||
            fetestexcept(FE_INVALID)   ||
            fetestexcept(FE_OVERFLOW)  ||
            fetestexcept(FE_UNDERFLOW)) m_Error = ERROR::FLOATING_POINT_ERROR;                                                          // floating-point error

            feclearexcept(FE_ALL_EXCEPT);                                                                                               // clear all FE traps
            
    }
    catch (const std::runtime_error& e) {                                                                                               // catch runtime exceptions
        // anything we catch here should not already have been displayed to the user,
        // so set the error value, display the error, and flag termination (do not rethrow the error)
        if (std::string(e.what()) == "FPE") m_Error = ERROR::FLOATING_POINT_ERROR;                                                      // floating-point error
        else                                m_Error = ERROR::ERROR;                                                                     // unspecified error
        SHOW_ERROR(m_Error);                                                                                                            // display error (don't throw here - handled by returning status)
        evolutionStatus = EVOLUTION_STATUS::ERROR;                                                                                      // evolution terminated
    }
    catch (int e) {
        // anything we catch here should already have been displayed to the user,
        // so just ensure error value is set and flag termination (do not rethrow the error)
        if (e != static_cast<int>(ERROR::NONE)) m_Error = static_cast<ERROR>(e);                                                        // specified errpr
        else                                    m_Error = ERROR::ERROR;                                                                 // unspecified error
        evolutionStatus = EVOLUTION_STATUS::ERROR;                                                                                      // evolution terminated
    }
    catch (...) {
        // anything we catch here should not already have been displayed to the user,
        // so set the error value, display the error, and flag termination (do not rethrow the error)
        m_Error = ERROR::ERROR;                                                                                                         // unspecified error
        SHOW_ERROR(m_Error);                                                                                                            // display error (don't throw here - handled by returning status)
        evolutionStatus = EVOLUTION_STATUS::ERROR;                                                                                      // evolution terminated
    }

    m_EvolutionStatus = evolutionStatus;

    (void)PrintSystemParameters();                                                                                                      // print (log) binary system parameters

    return evolutionStatus;
}

