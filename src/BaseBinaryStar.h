#ifndef __BaseBinaryStar_h__
#define __BaseBinaryStar_h__

#include "constants.h"
#include "typedefs.h"
#include "profiling.h"
#include "utils.h"
#include "vector3d.h"

#include "Log.h"
#include "Star.h"
#include "BinaryConstituentStar.h"

#include <boost/math/tools/roots.hpp>
#include <boost/numeric/odeint.hpp>

//#include <boost/math/special_functions/next.hpp>    // For float_distance.
//#include <boost/math/special_functions/cbrt.hpp>    // For boost::math::cbrt.

#include <tuple>                                    // for std::tuple and std::make_tuple.


class Log;
class Star;
class BinaryConstituentStar;


class BaseBinaryStar {

public:

    BaseBinaryStar(const unsigned long int p_Seed, const long int p_Id);

    void CopyMemberVariables(const BaseBinaryStar& p_Star) {

        m_Id                               = p_Star.m_Id;

        m_Error                            = p_Star.m_Error;

        m_EvolutionStatus                  = p_Star.m_EvolutionStatus;

        m_RandomSeed                       = p_Star.m_RandomSeed;

        m_CircularizationTimescale         = p_Star.m_CircularizationTimescale;

        m_CEDetails                        = p_Star.m_CEDetails;
        m_CircumbinaryDiskDetails           = p_Star.m_CircumbinaryDiskDetails;
        m_ActiveCircumbinaryDisk            = p_Star.m_ActiveCircumbinaryDisk;
        m_RestartTimestepAfterImmediateEvent = p_Star.m_RestartTimestepAfterImmediateEvent;

        m_Unbound                          = p_Star.m_Unbound;

        m_DCOFormationTime                 = p_Star.m_DCOFormationTime;
        
        m_Dt                               = p_Star.m_Dt;

        m_Eccentricity                     = p_Star.m_Eccentricity;
        m_EccentricityAtDCOFormation       = p_Star.m_EccentricityAtDCOFormation;
        m_EccentricityInitial              = p_Star.m_EccentricityInitial;
        m_EccentricityPreSN                = p_Star.m_EccentricityPreSN;
        m_EccentricityPreRLOF              = p_Star.m_EccentricityPreRLOF;
        m_EccentricityPrev                 = p_Star.m_EccentricityPrev;

        m_Flags                            = p_Star.m_Flags;
        
        m_FractionAccreted                 = p_Star.m_FractionAccreted;

        m_CosIPrime                        = p_Star.m_CosIPrime;
        m_IPrime                           = p_Star.m_IPrime;

        m_JLoss                            = p_Star.m_JLoss;

        m_Mass1Final                       = p_Star.m_Mass1Final;
        m_Mass2Final                       = p_Star.m_Mass2Final;

        m_MassEnv1                         = p_Star.m_MassEnv1;
        m_MassEnv2                         = p_Star.m_MassEnv2;
        
        m_MassLossRateInRLOF               = p_Star.m_MassLossRateInRLOF;

        m_aMassLossDiff                    = p_Star.m_aMassLossDiff;

        m_aAblationMassLossDiff            = p_Star.m_aAblationMassLossDiff;
        m_MassTransfer                     = p_Star.m_MassTransfer;
        m_aMassTransferDiff                = p_Star.m_aMassTransferDiff;    

        m_MassTransferTimescale            = p_Star.m_MassTransferTimescale;

        m_MassTransferTrackerHistory       = p_Star.m_MassTransferTrackerHistory;

        m_OrbitalVelocityPreSN             = p_Star.m_OrbitalVelocityPreSN;

        m_RLOFDetails                      = p_Star.m_RLOFDetails;
        m_RLOFDetails.propsPreMT           = p_Star.m_RLOFDetails.propsPreMT == &(p_Star.m_RLOFDetails.props1) ? &(m_RLOFDetails.props1) : &(m_RLOFDetails.props2);
        m_RLOFDetails.propsPostMT          = p_Star.m_RLOFDetails.propsPostMT == &(p_Star.m_RLOFDetails.props1) ? &(m_RLOFDetails.props1) : &(m_RLOFDetails.props2);

        m_SemiMajorAxis                    = p_Star.m_SemiMajorAxis;
        m_SemiMajorAxisAtDCOFormation      = p_Star.m_SemiMajorAxisAtDCOFormation;
        m_SemiMajorAxisInitial             = p_Star.m_SemiMajorAxisInitial;
        m_SemiMajorAxisPreSN               = p_Star.m_SemiMajorAxisPreSN;
        m_SemiMajorAxisPreRLOF             = p_Star.m_SemiMajorAxisPreRLOF;
        m_SemiMajorAxisPrev                = p_Star.m_SemiMajorAxisPrev;

        m_SupernovaState                   = p_Star.m_SupernovaState;

        m_SynchronizationTimescale1        = p_Star.m_SynchronizationTimescale1;
        m_SynchronizationTimescale2        = p_Star.m_SynchronizationTimescale2;

        m_SystemicVelocity                 = p_Star.m_SystemicVelocity;
        m_NormalizedOrbitalAngularMomentumVector = p_Star.m_NormalizedOrbitalAngularMomentumVector;
        m_ThetaE                           = p_Star.m_ThetaE;
        m_PhiE                             = p_Star.m_PhiE;  
        m_PsiE                             = p_Star.m_PsiE;  

        m_Time                             = p_Star.m_Time;
        m_TimePrev                         = p_Star.m_TimePrev;
        m_TimeToCoalescence                = p_Star.m_TimeToCoalescence;

        m_TotalAngularMomentumPrev         = p_Star.m_TotalAngularMomentumPrev;
        m_TotalAngularMomentum             = p_Star.m_TotalAngularMomentum;
        m_TotalAngularMomentumPreRLOF      = p_Star.m_TotalAngularMomentumPreRLOF;

        m_TotalEnergy                      = p_Star.m_TotalEnergy;

        m_OrbitalAngularMomentumPrev       = p_Star.m_OrbitalAngularMomentumPrev;
        m_OrbitalAngularMomentum           = p_Star.m_OrbitalAngularMomentum;

        m_OrbitalEnergyPrev                = p_Star.m_OrbitalEnergyPrev;
        m_OrbitalEnergy                    = p_Star.m_OrbitalEnergy;

        m_ZetaLobe                         = p_Star.m_ZetaLobe;
        m_ZetaStar                         = p_Star.m_ZetaStar;

        // copy the constituent stars and pointers

        m_Star1     = p_Star.m_Star1 ? new BinaryConstituentStar(*(p_Star.m_Star1)) : nullptr;
        m_Star2     = p_Star.m_Star2 ? new BinaryConstituentStar(*(p_Star.m_Star2)) : nullptr;

        m_Donor     = p_Star.m_Donor    ? (p_Star.m_Donor    == p_Star.m_Star1 ? m_Star1 : m_Star2) : nullptr;
        m_Accretor  = p_Star.m_Accretor ? (p_Star.m_Accretor == p_Star.m_Star1 ? m_Star1 : m_Star2) : nullptr;

        m_Supernova = p_Star.m_Supernova ? (p_Star.m_Supernova == p_Star.m_Star1 ? m_Star1 : m_Star2) : nullptr;
        m_Companion = p_Star.m_Companion ? (p_Star.m_Companion == p_Star.m_Star1 ? m_Star1 : m_Star2) : nullptr;

    }

    // Copy constructor
    BaseBinaryStar(const BaseBinaryStar& p_Star) {

        m_ObjectId          = globalObjectId++;                     // get unique object id (don't copy source)
        m_ObjectPersistence = OBJECT_PERSISTENCE::PERMANENT;        // permanent - not an ephemeral clone

        CopyMemberVariables(p_Star);                                // copy member variables
    }


    virtual ~BaseBinaryStar() { delete m_Star1; delete m_Star2; }


    // object identifiers - all classes have these
    OBJECT_ID           ObjectId() const                            { return m_ObjectId; }
    OBJECT_TYPE         ObjectType() const                          { return OBJECT_TYPE::BASE_BINARY_STAR; }
    OBJECT_PERSISTENCE  ObjectPersistence() const                   { return m_ObjectPersistence; }
    STELLAR_TYPE        StellarType() const                         { return STELLAR_TYPE::BINARY_STAR; }
    long int            Id() const                                  { return m_Id; }


    // getters - alphabetically
    bool                CEAtLeastOnce() const                       { return m_CEDetails.CEEcount > 0; }
    unsigned int        CEEventCount() const                        { return m_CEDetails.CEEcount; }
    double              CircularizationTimescale() const            { return m_CircularizationTimescale; }
    bool                CircumbinaryDiskFormed() const              { return m_CircumbinaryDiskDetails.formed; }
    double              CircumbinaryDiskInitialMass() const         { return m_CircumbinaryDiskDetails.initialReservoirMass; }
    double              CircumbinaryDiskMassSupplied() const        { return m_CircumbinaryDiskDetails.massSupplied; }
    double              CircumbinaryDiskMassRetained1() const       { return m_CircumbinaryDiskDetails.massRetained1; }
    double              CircumbinaryDiskMassRetained2() const       { return m_CircumbinaryDiskDetails.massRetained2; }
    double              CircumbinaryDiskSemiMajorAxisPre() const    { return m_CircumbinaryDiskDetails.semiMajorAxisPre; }
    double              CircumbinaryDiskSemiMajorAxisPost() const   { return m_CircumbinaryDiskDetails.semiMajorAxisPost; }
    double              CircumbinaryDiskEccentricityPre() const     { return m_CircumbinaryDiskDetails.eccentricityPre; }
    double              CircumbinaryDiskEccentricityPost() const    { return m_CircumbinaryDiskDetails.eccentricityPost; }
    double              CircumbinaryDiskFormationTime() const      { return m_CircumbinaryDiskDetails.formationTime; }
    double              CircumbinaryDiskMass1AtFormation() const   { return m_CircumbinaryDiskDetails.mass1AtFormation; }
    double              CircumbinaryDiskMass2AtFormation() const   { return m_CircumbinaryDiskDetails.mass2AtFormation; }
    STELLAR_TYPE        CircumbinaryDiskStellarType1AtFormation() const { return m_CircumbinaryDiskDetails.stellarType1AtFormation; }
    STELLAR_TYPE        CircumbinaryDiskStellarType2AtFormation() const { return m_CircumbinaryDiskDetails.stellarType2AtFormation; }
    unsigned int        CommonEnvelopeEventCount() const            { return m_CEDetails.CEEcount; }
    bool                Unbound() const                             { return m_Unbound; }
    bool                DoubleCoreCE() const                        { return m_CEDetails.doubleCoreCE; }
    double              Dt() const                                  { return m_Dt; }
    double              Eccentricity() const                        { return m_Eccentricity; }
    double              EccentricityAtDCOFormation() const          { return m_EccentricityAtDCOFormation; }
    double              EccentricityInitial() const                 { return m_EccentricityInitial; }
    double              EccentricityPostCEE() const                 { return m_CEDetails.postCEE.eccentricity; }
    double              EccentricityPreSN() const                   { return m_EccentricityPreSN; }
    double              EccentricityPreCEE() const                  { return m_CEDetails.preCEE.eccentricity; }
    ERROR               Error() const                               { return m_Error; }
    EVOLUTION_STATUS    EvolutionStatus() const                     { return m_EvolutionStatus; }
    double              FractionAccreted() const                    { return m_FractionAccreted; }
    bool                HasOnlyOneOf(STELLAR_TYPE_LIST p_List) const;
    bool                HasOneOf(STELLAR_TYPE_LIST p_List) const;
    bool                HasStarsTouching() const                    { return (utils::Compare(m_SemiMajorAxis, 0.0) > 0) && (m_SemiMajorAxis <= RSOL_TO_AU * (m_Star1->Radius() + m_Star2->Radius())); }
    bool                HasTwoOf(STELLAR_TYPE_LIST p_List) const;
    bool                ImmediateRLOFPostCEE() const                { return m_RLOFDetails.immediateRLOFPostCEE; }
    DBL_DBL_DBL_DBL     ImKnm1_tidal() const                        { return m_Star1->CalculateImKnmTidal(OrbitalAngularVelocity(), m_SemiMajorAxis, m_Star2->Mass()); }
    DBL_DBL_DBL_DBL     ImKnm2_tidal() const                        { return m_Star2->CalculateImKnmTidal(OrbitalAngularVelocity(), m_SemiMajorAxis, m_Star1->Mass());}
    DBL_DBL_DBL_DBL     ImKnm1_tidal_eq() const                     { return m_Star1->CalculateImKnmEquilibrium(OrbitalAngularVelocity(), m_SemiMajorAxis, m_Star2->Mass()); }
    DBL_DBL_DBL_DBL     ImKnm2_tidal_eq() const                     { return m_Star2->CalculateImKnmEquilibrium(OrbitalAngularVelocity(), m_SemiMajorAxis, m_Star1->Mass()); }
    DBL_DBL_DBL_DBL     ImKnm1_tidal_dyn() const                    { return m_Star1->CalculateImKnmDynamical(OrbitalAngularVelocity(), m_SemiMajorAxis, m_Star2->Mass()); }
    DBL_DBL_DBL_DBL     ImKnm2_tidal_dyn() const                    { return m_Star2->CalculateImKnmDynamical(OrbitalAngularVelocity(), m_SemiMajorAxis, m_Star1->Mass()); }
    STELLAR_TYPE        InitialStellarType1() const                 { return m_Star1->InitialStellarType(); }
    STELLAR_TYPE        InitialStellarType2() const                 { return m_Star2->InitialStellarType(); }
    bool                IsHMXRBinary() const;
    bool                IsBHandBH() const                           { return HasTwoOf({STELLAR_TYPE::BLACK_HOLE}); }
    bool                IsDCO() const                               { return !OPTIONS->IncludeWDBinariesAsDCO()
                                                                                ? HasTwoOf({STELLAR_TYPE::NEUTRON_STAR, STELLAR_TYPE::BLACK_HOLE})
                                                                                : HasTwoOf({STELLAR_TYPE::NEUTRON_STAR, STELLAR_TYPE::BLACK_HOLE, STELLAR_TYPE::HELIUM_WHITE_DWARF, STELLAR_TYPE::CARBON_OXYGEN_WHITE_DWARF, STELLAR_TYPE::OXYGEN_NEON_WHITE_DWARF});
                                                                    }
    bool                IsNSandBH() const                           { return HasOneOf({STELLAR_TYPE::NEUTRON_STAR}) && HasOneOf({STELLAR_TYPE::BLACK_HOLE}); }
    bool                IsNSandNS() const                           { return HasTwoOf({STELLAR_TYPE::NEUTRON_STAR}); }
    bool                IsMRandNS() const                           { return HasOneOf({STELLAR_TYPE::NEUTRON_STAR}) && HasOneOf({STELLAR_TYPE::MASSLESS_REMNANT}); }
    bool                IsMRandRemant() const                       { return HasOneOf({STELLAR_TYPE::MASSLESS_REMNANT}) && HasOneOf({STELLAR_TYPE::HELIUM_WHITE_DWARF, STELLAR_TYPE::CARBON_OXYGEN_WHITE_DWARF, STELLAR_TYPE::OXYGEN_NEON_WHITE_DWARF, STELLAR_TYPE::NEUTRON_STAR, STELLAR_TYPE::BLACK_HOLE}); }
    bool                IsUnbound() const                           { return (utils::Compare(m_SemiMajorAxis, 0.0) <= 0 || (utils::Compare(m_Eccentricity, 1.0) > 0)); }         // semi major axis <= 0.0 means unbound, presumably by SN)
    bool                IsWDandWD() const                           { return HasTwoOf({STELLAR_TYPE::HELIUM_WHITE_DWARF, STELLAR_TYPE::CARBON_OXYGEN_WHITE_DWARF, STELLAR_TYPE::OXYGEN_NEON_WHITE_DWARF}); }
    double              Mass1PostCEE() const                        { return m_Star1->MassPostCEE(); }
    double              Mass1PreCEE() const                         { return m_Star1->MassPreCEE(); }
    double              Mass2PostCEE() const                        { return m_Star2->MassPostCEE(); }
    double              Mass2PreCEE() const                         { return m_Star2->MassPreCEE(); }
    double              MassEnv1() const                            { return m_MassEnv1; }
    double              MassEnv2() const                            { return m_MassEnv2; }
    bool                MassesEquilibrated() const                  { return m_Flags.massesEquilibrated; }
    bool                MassesEquilibratedAtBirth() const           { return m_Flags.massesEquilibratedAtBirth; }
    MT_TRACKING         MassTransferTrackerHistory() const          { return m_MassTransferTrackerHistory; }
    bool                MergesInHubbleTime() const                  { return m_Flags.mergesInHubbleTime; }
    bool                OptimisticCommonEnvelope() const            { return m_CEDetails.optimisticCE; }
    double              OrbitalAngularMomentumVectorX() const       { return m_NormalizedOrbitalAngularMomentumVector.xValue(); }
    double              OrbitalAngularMomentumVectorY() const       { return m_NormalizedOrbitalAngularMomentumVector.yValue(); }
    double              OrbitalAngularMomentumVectorZ() const       { return m_NormalizedOrbitalAngularMomentumVector.zValue(); }
    double              OrbitalAngularVelocity() const              { return std::sqrt(G_AU_Msol_yr * (m_Star1->Mass() + m_Star2->Mass()) / (m_SemiMajorAxis * m_SemiMajorAxis * m_SemiMajorAxis)); }      // rads/year
    double              OrbitalVelocityPreSN() const                { return m_OrbitalVelocityPreSN; }
    double              Periastron() const                          { return m_SemiMajorAxis * (1.0 - m_Eccentricity); }
    double              PeriastronRsol() const                      { return Periastron() * AU_TO_RSOL; }
    double              Radius1PostCEE() const                      { return m_Star1->RadiusPostCEE(); }
    double              Radius2PostCEE() const                      { return m_Star2->RadiusPostCEE(); }
    double              Radius1PreCEE() const                       { return m_Star1->RadiusPreCEE(); }
    double              Radius2PreCEE() const                       { return m_Star2->RadiusPreCEE(); }
    unsigned long int   RandomSeed() const                          { return m_RandomSeed; }
    BinaryRLOFDetailsT  RLOFDetails() const                         { return m_RLOFDetails; }
    bool                RLOFSecondaryPostCEE() const                { return m_Star2->RLOFPostCEE(); }
    double              RocheLobe1to2PostCEE() const                { return m_CEDetails.postCEE.rocheLobe1to2; }
    double              RocheLobe1to2PreCEE() const                 { return m_CEDetails.preCEE.rocheLobe1to2; }
    double              RocheLobe2to1PostCEE() const                { return m_CEDetails.postCEE.rocheLobe2to1; }
    double              RocheLobe2to1PreCEE() const                 { return m_CEDetails.preCEE.rocheLobe2to1; }
    double              RocheLobeRadius1() const                    { return CalculateRocheLobeRadius_Static(m_Star1->Mass(), m_Star2->Mass()) * SemiMajorAxisRsol() * (1-Eccentricity()); }
    double              RocheLobeRadius2() const                    { return CalculateRocheLobeRadius_Static(m_Star2->Mass(), m_Star1->Mass()) * SemiMajorAxisRsol() * (1-Eccentricity()); }
    double              StarToRocheLobeRadiusRatio1() const         { return m_Star1->StarToRocheLobeRadiusRatio(m_SemiMajorAxis, m_Eccentricity); }
    double              StarToRocheLobeRadiusRatio2() const         { return m_Star2->StarToRocheLobeRadiusRatio(m_SemiMajorAxis, m_Eccentricity); }
    double              SemiMajorAxisAfterStage1CEE() const         { return m_CEDetails.postCEE.semiMajorAxisAfterStage1; }
    double              SemiMajorAxisAtDCOFormation() const         { return m_SemiMajorAxisAtDCOFormation; }
    double              SemiMajorAxisInitial() const                { return m_SemiMajorAxisInitial; }
    double              SemiMajorAxisPostCEE() const                { return m_CEDetails.postCEE.semiMajorAxis; }
    double              SemiMajorAxisPreSN() const                  { return m_SemiMajorAxisPreSN; }
    double              SemiMajorAxisPreCEE() const                 { return m_CEDetails.preCEE.semiMajorAxis; }
    double              SemiMajorAxis() const                       { return m_SemiMajorAxis; }
    double              SemiMajorAxisRsol() const                   { return m_SemiMajorAxis * AU_TO_RSOL; }
    bool                SimultaneousRLOF() const                    { return m_RLOFDetails.simultaneousRLOF; }
    bool                StableRLOFPostCEE() const                   { return m_RLOFDetails.stableRLOFPostCEE; }
    bool                StellarMerger() const                       { return m_Flags.stellarMerger; }
    bool                StellarMergerAtBirth() const                { return m_Flags.stellarMergerAtBirth; }
    STELLAR_TYPE        StellarType1() const                        { return m_Star1->StellarType(); }
    STELLAR_TYPE        StellarType1PostCEE() const                 { return m_Star1->StellarTypePostCEE(); }
    STELLAR_TYPE        StellarType1PreCEE() const                  { return m_Star1->StellarTypePreCEE(); }
    STELLAR_TYPE        StellarType2() const                        { return m_Star2->StellarType(); }
    STELLAR_TYPE        StellarType2PostCEE() const                 { return m_Star2->StellarTypePostCEE(); }
    STELLAR_TYPE        StellarType2PreCEE() const                  { return m_Star2->StellarTypePreCEE(); }
    double              SN_OrbitInclinationAngle() const            { return m_ThetaE; }
    SN_STATE            SN_State() const                            { return m_SupernovaState; }
    double              SynchronizationTimescale1() const           { return m_SynchronizationTimescale1; }
    double              SynchronizationTimescale2() const           { return m_SynchronizationTimescale2; }
    double              SystemicSpeed() const                       { return m_SystemicVelocity.Magnitude(); }
    double              SystemicVelocityX() const                   { return m_SystemicVelocity.xValue(); }
    double              SystemicVelocityY() const                   { return m_SystemicVelocity.yValue(); }
    double              SystemicVelocityZ() const                   { return m_SystemicVelocity.zValue(); }
    double              Time() const                                { return m_Time; }
    double              TimeToCoalescence() const                   { return m_TimeToCoalescence; }
    double              TotalAngularMomentum() const                { return m_TotalAngularMomentum; }
    double              TotalEnergy() const                         { return m_TotalEnergy; }
    double              ZetaLobe() const                    	    { return m_ZetaLobe; }
    double              ZetaStar() const                            { return m_ZetaStar; }

    // setters
    void                SetObjectId(const OBJECT_ID p_ObjectId)                { m_ObjectId = p_ObjectId; }
    void                SetPersistence(const OBJECT_PERSISTENCE p_Persistence) { m_ObjectPersistence = p_Persistence; }

    // member functions - alphabetically
            COMPAS_VARIABLE        BinaryPropertyValue(const T_ANY_PROPERTY p_Property) const;

    static  double                 CalculateRocheLobeRadius_Static(const double p_MassPrimary, const double p_MassSecondary);

            EVOLUTION_STATUS       Evolve();

            bool                   PrintSwitchLog(const bool p_PrimarySwitching, const bool p_IsMerger = false) {       // print to the switch log file
                                       return OPTIONS->SwitchLog()                                                      // switch logging enabled?
                                           ? (LOGGING->ObjectSwitchingPersistence() == OBJECT_PERSISTENCE::PERMANENT    // yes, switch logging enabled - is this a 'permanent' object (i.e. not an ephemeral clone)?
                                               ? LOGGING->LogBSESwitchLog(this, p_PrimarySwitching, p_IsMerger)         // yes, permanent - log it
                                               : true                                                                   // no, ephemeral - ignore the log request
                                             )
                                           : true;                                                                      // no - switch logging not enabled - ignore the log request
                                    }

            COMPAS_VARIABLE        PropertyValue(const T_ANY_PROPERTY p_Property) const;

            BinaryConstituentStar* Star1() { return m_Star1; }                              // Returns a pointer to the primary - here mainly to support the BSE Switch Log. Be careful!
            BinaryConstituentStar* Star2() { return m_Star2; }                              // Returns a pointer to the secondary - here mainly to support the BSE Switch Log. Be careful!

private:

    BaseBinaryStar() { }

    OBJECT_ID           m_ObjectId;                                                         // Instantiated object's unique object id
    OBJECT_PERSISTENCE  m_ObjectPersistence;                                                // Instantiated object's persistence (permanent or ephemeral)
    long int            m_Id;                                                               // Id used to name detailed output file - uses p_Id as passed (usually the index number of multiple binaries being produced)

    ERROR               m_Error;                                                            // Records most recent error encountered for this binary

    // member variables - alphabetical in groups (sort of...)

    EVOLUTION_STATUS    m_EvolutionStatus;                                                  // Records the status of the evolution of the star

    unsigned long int   m_RandomSeed;                                                       // Random seed for this binary

    BinaryCEDetailsT    m_CEDetails;                                                        // Common Event details

    // Cached initial and final quantities written to one CBD event record.
    struct CircumbinaryDiskDetailsT {
        bool   formed            = false;                                                    // A post-CE circumbinary disk formed and was evolved
        double initialReservoirMass = DEFAULT_INITIAL_DOUBLE_VALUE;                             // Initial CBD reservoir intended to be supplied (Msol)
        double massSupplied      = DEFAULT_INITIAL_DOUBLE_VALUE;                             // Mass actually supplied to the binary through the CBD (Msol)
        double massRetained1     = DEFAULT_INITIAL_DOUBLE_VALUE;                             // Mass retained by star 1 during CBD accretion (Msol)
        double massRetained2     = DEFAULT_INITIAL_DOUBLE_VALUE;                             // Mass retained by star 2 during CBD accretion (Msol)
        double semiMajorAxisPre  = DEFAULT_INITIAL_DOUBLE_VALUE;                             // Semi-major axis before CBD evolution (Rsol)
        double semiMajorAxisPost = DEFAULT_INITIAL_DOUBLE_VALUE;                             // Semi-major axis after CBD evolution (Rsol)
        double eccentricityPre   = DEFAULT_INITIAL_DOUBLE_VALUE;                             // Eccentricity before CBD evolution
        double eccentricityPost  = DEFAULT_INITIAL_DOUBLE_VALUE;                             // Eccentricity after CBD evolution
        double formationTime     = DEFAULT_INITIAL_DOUBLE_VALUE;                             // COMPAS time at CBD formation (Myr)
        double mass1AtFormation  = DEFAULT_INITIAL_DOUBLE_VALUE;                             // Star 1 mass at CBD formation (Msol)
        double mass2AtFormation  = DEFAULT_INITIAL_DOUBLE_VALUE;                             // Star 2 mass at CBD formation (Msol)
        STELLAR_TYPE stellarType1AtFormation = STELLAR_TYPE::NONE;                           // Star 1 type at CBD formation
        STELLAR_TYPE stellarType2AtFormation = STELLAR_TYPE::NONE;                           // Star 2 type at CBD formation
    }                   m_CircumbinaryDiskDetails{};

    // Persistent reservoir and delivery state for an active CBD that is
    // still being evolved alongside ordinary COMPAS timesteps.
    struct ActiveCircumbinaryDiskT {
        bool   active                    = false;                                             // CBD is currently draining over ordinary COMPAS timesteps
        double initialReservoirMass      = 0.0;                                               // Intended mass of CBD reservoir at formation (Msol)
        double remainingReservoirMass    = 0.0;                                               // CBD reservoir mass not yet supplied (Msol)
        double supplyRateMsolPerYear     = 0.0;                                               // Uniform CBD supply rate (Msol yr^-1)
        double remainingLifetimeYears    = 0.0;                                               // CBD lifetime still to be evolved (yr)
        double massSupplied             = 0.0;                                               // Cumulative mass actually supplied through the CBD (Msol)
        double massRetained1            = 0.0;                                               // Cumulative CBD-supplied mass retained by star 1 (Msol)
        double massRetained2            = 0.0;                                               // Cumulative CBD-supplied mass retained by star 2 (Msol)
    }                   m_ActiveCircumbinaryDisk{};

    bool                m_RestartTimestepAfterImmediateEvent;                                // Restart the timestep before aging stars after an instantaneous event

    double              m_CircularizationTimescale;
   
    bool                m_Unbound;                                                          // Binary unbound?

    double              m_Dt;                                                               // Timestep

    double              m_Eccentricity;                                                     // Initial eccentricity
    double              m_EccentricityAtDCOFormation;                                       // Eccentricity at DCO formation
    double              m_EccentricityInitial;                                              // Record initial eccentricity
    double              m_EccentricityPreSN;                                                // Eccentricity prior to supernova
    double              m_EccentricityPreRLOF;                                              // Eccentricity immediately before first RLOF in the current episode
    double              m_EccentricityPrev;                                                 // Eccentricity at previous timestep

    struct FLAGS {                                                                          // Miscellaneous flags

        bool massesEquilibrated;                                                            // Indicates whether stars had masses equilbrated at some stage after birth
        bool massesEquilibratedAtBirth;                                                     // Indicates whether stars had masses equilbrated at birth

        bool mergesInHubbleTime;                                                            // Indicates if the stars merge in Hubble Time

        bool stellarMerger;                                                                 // Indicates that the constituent stars merged
        bool stellarMergerAtBirth;                                                          // Indicates that the constituent stars were touching at bierth

    }                   m_Flags;

    double	            m_FractionAccreted;	                                                // Fraction of mass accreted from the donor during mass transfer

    double              m_CosIPrime;
    double              m_IPrime;  

    double	            m_JLoss;			                                                // Specific angular momentum with which mass is lost during non-conservative mass transfer

    double              m_Mass1Final;                                                       // Star1 mass in Msol after losing its envelope (in this case, we assume it loses all of its envelope)
    double              m_Mass2Final;                                                       // Star2 mass in Msol after losing its envelope (in this case, we assume it loses all of its envelope)

    double              m_MassEnv1;                                                         // Star1 envelope mass in Msol
    double              m_MassEnv2;                                                         // Star2 envelope mass in Msol
    
    double              m_MassLossRateInRLOF;                                               // Rate of mass loss from donor during mass transfer (Msol/Myr)

    double              m_aMassLossDiff;

    double              m_aAblationMassLossDiff;
    bool                m_MassTransfer;
    double              m_aMassTransferDiff;
    
    MT_TIMESCALE        m_MassTransferTimescale;

    MT_TRACKING         m_MassTransferTrackerHistory;

    double              m_OrbitalVelocityPreSN;

    BinaryRLOFDetailsT  m_RLOFDetails;                                                      // RLOF details

    double              m_SemiMajorAxis;                                                    // Semi-major axis
    double              m_SemiMajorAxisAtDCOFormation;                                      // Semi-major axis at DCO formation
    double              m_SemiMajorAxisInitial;                                             // Record initial semi-major axis
    double              m_SemiMajorAxisPreSN;                                               // Semi-major axis prior to supernova
    double              m_SemiMajorAxisPreRLOF;                                             // Semi-major axis immediately before first RLOF in the current episode
    double              m_SemiMajorAxisPrev;                                                // Semi-major axis at previous timestep

    SN_STATE            m_SupernovaState;                                                   // Indicates which star (or stars) are undergoing / have undergone a supernova event

    double              m_SynchronizationTimescale1;
    double              m_SynchronizationTimescale2;

    Vector3d            m_SystemicVelocity;                                                 // Systemic velocity vector, relative to ZAMS Center of Mass
    Vector3d            m_NormalizedOrbitalAngularMomentumVector;                           // Orbital AM vector postSN, in preSN frame
    double              m_ThetaE;                                                           // Euler Theta
    double              m_PhiE;                                                             // Euler Phi                
    double              m_PsiE;                                                             // Euler Psi
    
    double              m_Time;                                                             // Physical simulation time
    double              m_TimePrev;                                                         // Previous simulation time
    double              m_TimeToCoalescence;                                                // Coalescence time
    double              m_DCOFormationTime;                                                 // Time of DCO formation

    double              m_TotalAngularMomentum;
    double              m_TotalAngularMomentumPreRLOF;
    double              m_TotalAngularMomentumPrev;

    double              m_TotalEnergy;

    double              m_OrbitalAngularMomentumPrev;
    double              m_OrbitalAngularMomentum;

    double              m_DaDtGW;                                                           // Change in semi-major axis per time due to gravitational radiation
    double              m_DeDtGW;                                                           // Change in eccentricity per time due to gravitational radiation

    double              m_OrbitalEnergyPrev;
    double              m_OrbitalEnergy;

    double              m_ZetaLobe;
    double              m_ZetaStar;

    // thresholds flags for system detailed output file
    DBL_VECTOR          m_SystemSnapshotAgeFlags1;
    DBL_VECTOR          m_SystemSnapshotAgeFlags2;
    BOOL_VECTOR         m_SystemSnapshotTimeFlags;

    // Binaries contain two stars
    BinaryConstituentStar *m_Star1;                                                         // Initially more massive star - the primary
    BinaryConstituentStar *m_Star2;                                                         // Initially less massive star - the secondary

    BinaryConstituentStar *m_Donor;                                                         // Pointer to the donor for mass transfer
    BinaryConstituentStar *m_Accretor;                                                      // Pointer to the accretor for mass transfer

    BinaryConstituentStar *m_Supernova;                                                     // Pointer to the star that is undergoing / has undergone a supernova event
    BinaryConstituentStar *m_Companion;                                                     // Pointer to the companion star to the supernova


    // member functions - alphabetical in groups (sort of...)

    double  CalculateAngularMomentum(const double p_SemiMajorAxis,
                                     const double p_Eccentricity,
                                     const double p_Star1Mass,
                                     const double p_Star2Mass,
                                     const double p_Star1SpinAngularVelocity,
                                     const double p_Star2SpinAngularVelocity,
                                     const double p_Star1MomentOfInertia,
                                     const double p_Star2MomentOfInertia) const;

    double  CalculateAngularMomentum() const                                    { return CalculateAngularMomentum(m_SemiMajorAxis, m_Eccentricity, m_Star1->Mass(), m_Star2->Mass(), m_Star1->Omega(), m_Star2->Omega(), m_Star1->CalculateMomentOfInertiaAU(), m_Star2->CalculateMomentOfInertiaAU()); }

    void    CalculateGravitationalRadiation();
    void    EmitGravitationalWave(const double p_Dt);

    double  ChooseTimestep(const double p_Factor = 1.0);

    void    CalculateEnergyAndAngularMomentum();

    double  CalculateDEccentricityTidalDt(const DBL_DBL_DBL_DBL p_ImKnm, const BinaryConstituentStar* p_Star);
    double  CalculateDOmegaTidalDt(const DBL_DBL_DBL_DBL p_ImKnm, const BinaryConstituentStar* p_Star);
    double  CalculateDSemiMajorAxisTidalDt(const DBL_DBL_DBL_DBL p_ImKnm, const BinaryConstituentStar* p_Star);
    
    static double CalculateGammaAngularMomentumLoss_Static(const double p_DonorMass, const double p_AccretorMass, const bool p_IsAccretorDegenerate, const bool p_IsCommonEnvelope);
    double  CalculateGammaAngularMomentumLoss(const double p_DonorMass, const double p_AccretorMass) { return CalculateGammaAngularMomentumLoss_Static(p_DonorMass, p_AccretorMass, m_Accretor->IsDegenerate(), false); }
    double  CalculateGammaAngularMomentumLoss()                                 { return CalculateGammaAngularMomentumLoss(m_Donor->Mass(), m_Accretor->Mass()); }


    void    CalculateMassTransfer(const double p_Dt);

    double  CalculateMassTransferOrbit(const double                 p_DonorMass,
                                       const double                 p_DeltaMassDonor,
                                       const double                 p_AccretorMass,
                                       const bool                   p_IsAccretorDegenerate,
                                       const double                 p_FractionAccreted,
                                       const bool                   p_IsCommonEnvelope);

    
    double  CalculateMassTransferOrbit(const double                 p_DonorMass,
                                       const double                 p_DeltaMassDonor, 
                                             BinaryConstituentStar& p_Accretor, 
                                       const double                 p_FractionAccreted,
                                       const bool                   p_IsCommonEnvelope) { return CalculateMassTransferOrbit(p_DonorMass, p_DeltaMassDonor, p_Accretor.Mass(), p_Accretor.IsDegenerate(), p_FractionAccreted, p_IsCommonEnvelope); }

    
    
    void    CalculateWindsMassLoss(double p_Dt);

    double CalculateAblationMassLossRateConstantEfficiency(const double p_CompanionMass,
                                                           const double p_CompanionRadius,
                                                           const double p_MomentOfInertia,
                                                           const double p_NSSpinDotPeriod,
                                                           const double p_NSSpinPeriod,
                                                           const double p_SemiMajorAxis_rsol) const;

    double CalculateAblationMassLossRateGinzburgQuataertEfficiency(const double p_CompanionMass,
                                                           const double p_CompanionRadius,
                                                           const double p_NSMomentofInertia,
                                                           const double p_NSSpinDotPeriod,
                                                           const double p_NSSpinPeriod,
                                                           const double p_SemiMajorAxis_rsol) const;

    double CalculateAblationOrbitalAngularMomentumLossWind(const double p_DeltaMassAblation,
                                                           const double p_CompanionMass,
                                                           const double p_TotalMass,
                                                           const double p_SemiMajorAxis,
                                                           const double p_OrbitalPeriod,
                                                           const double p_Eccentricity) const;

    double CalculateAblationOrbitalAngularMomentumLossMagnetic(const double p_CompanionRadius,
                                                           const double p_CompanionMagneticField,
                                                           const double p_MdotAblation,
                                                           const double p_OrbitalPeriod,
                                                           const double p_Dt) const;



    double CalculateAblationMassLossRate() const;                                               
    void CalculateAblationMassLoss(const double p_Dt);

    void    InitialiseMassTransfer();

    double  CalculateOrbitalAngularMomentum(const double p_Star1Mass,
                                            const double p_Star2Mass,
                                            const double p_SemiMajorAxis,
                                            const double p_Eccentricity) const  { return ((p_Star1Mass * p_Star2Mass) / (p_Star1Mass + p_Star2Mass)) * std::sqrt(G_AU_Msol_yr * (p_Star1Mass + p_Star2Mass) * p_SemiMajorAxis * (1.0 - (p_Eccentricity * p_Eccentricity))); }

    double  CalculateOrbitalEnergy(const double p_Mu,
                                   const double p_Mass,
                                   const double p_SemiMajorAxis) const          { return -(G_AU_Msol_yr * p_Mu * p_Mass) / (2.0 * p_SemiMajorAxis); }

    double  CalculateZetaRocheLobe(const double p_jLoss, const double p_beta) const;

    double  CalculateTimeToCoalescence(double a0, double e0, double m1, double m2) const;

    double  CalculateTotalEnergy(const double p_SemiMajorAxis,
                                 const double p_Star1Mass,
                                 const double p_Star2Mass,
                                 const double p_Star1SpinAngularVelocity,
                                 const double p_Star2SpinAngularVelocity,
                                 const double p_Star1MomentOfInertia,
                                 const double p_Star2MomentOfInertia) const;

    double  CalculateTotalEnergy() const                                        { return CalculateTotalEnergy(m_SemiMajorAxis, m_Star1->Mass(), m_Star2->Mass(), m_Star1->Omega(), m_Star2->Omega(), m_Star1->CalculateMomentOfInertiaAU(), m_Star2->CalculateMomentOfInertiaAU()); }

    void    EvaluateBinary(const double p_Dt);

    void    EvaluateSupernovae();

    // CE/CBD helper functions.  The CBD physics lives in the CircumbinaryDisk* implementation files;
    // these helpers keep ResolveCommonEnvelopeEvent() focused on the CE flow
    // while handling COMPAS-specific state mutation, immediate-RLOF checks,
    // AIC state changes, and CBD event logging.
    double  CalculatePostCommonEnvelopeEccentricity() const;
    void    ApplyCircumbinaryDiskAfterCommonEnvelope(const STELLAR_TYPE p_StellarType1PreCE,
                                                     const STELLAR_TYPE p_StellarType2PreCE,
                                                     const double       p_Mass1PreCE,
                                                     const double       p_Mass2PreCE,
                                                     const bool         p_EnvelopeFlag1,
                                                     const bool         p_EnvelopeFlag2);
    void    EvolveActiveCircumbinaryDiskOneTimestep(const double p_Dt);
    void    FinaliseActiveCircumbinaryDisk();
    void    ApplyCircumbinaryDiskMassChange(BinaryConstituentStar *p_Star,
                                            const double           p_FinalMass);

    ERROR   EvolveOneTimestep(const double p_Dt);
    void    EvolveOneTimestepPreamble(const double p_Dt);

    void    ProcessTides(const double p_Dt);

    double  ResolveAccretionAngularMomentumGain(BinaryConstituentStar *p_Accretor, BinaryConstituentStar *p_Donor, double p_MassChange);
    void    ResolveCoalescence();
    void    ResolveCommonEnvelopeEvent();
    void    ResolveMainSequenceMerger();
    void    ResolveMassChanges();
    void    ResolveSupernova();
    
    


    void    SetInitialValues(const unsigned long int p_Seed, const long int p_Id);
    void    SetRemainingValues();

    void    SetPostCEEValues(const double p_SemiMajorAxis,
                             const double p_SemiMajorAxisAfterStage1,
                             const double p_Eccentricity,
                             const double p_RocheLobe1to2,
                             const double p_RocheLobe2to1);

    void    SetPreCEEValues(const double p_SemiMajorAxis,
                            const double p_Eccentricity,
                            const double p_RocheLobe1to2,
                            const double p_RocheLobe2to1);

    bool    ShouldResolveNeutrinoRocketMechanism() const                        { return (OPTIONS->RocketKickMagnitude1() > 0) || (OPTIONS->RocketKickMagnitude2() > 0); }
    
    void    StashRLOFProperties(const MT_TIMING p_Which);

    void    UpdateSystemicVelocity(Vector3d p_newVelocity)                      { m_SystemicVelocity += p_newVelocity; } 

    // printing functions

    bool LogMergerToSwitchLog() {
        // switchlog merger records come in pairs - one for each star
        // record merger for primary
        LOGGING->SetSwitchParameters(m_ObjectId, ObjectType(), m_ObjectPersistence, m_Star1->StellarType(), m_Star1->StellarType());        // store switch details to LOGGING service
        if (PrintSwitchLog(true, true)) {                                                                                                   // record merger details to switchlog
            // record merger for secondary
            LOGGING->SetSwitchParameters(m_ObjectId, ObjectType(), m_ObjectPersistence, m_Star2->StellarType(), m_Star2->StellarType());    // store switch details to LOGGING service
            return PrintSwitchLog(false, true);                                                                                             // record merger details to switchlog
        }
        return false;
    }

    bool PrintRLOFParameters(const RLOF_RECORD_TYPE p_RecordType = RLOF_RECORD_TYPE::DEFAULT);
    
    bool PrintSystemParameters(const BSE_SYSPARMS_RECORD_TYPE p_RecordType = BSE_SYSPARMS_RECORD_TYPE::DEFAULT) const { 
        return LOGGING->LogBSESystemParameters(this, p_RecordType);
    }
    
    bool PrintSystemSnapshotLog(const BSE_SYSTEM_SNAPSHOT_RECORD_TYPE p_RecordType = BSE_SYSTEM_SNAPSHOT_RECORD_TYPE::DEFAULT) const { 
        return LOGGING->LogBSESystemSnapshotLog(this, p_RecordType);
    }
    
    bool PrintDetailedOutput(const long int p_Id, const BSE_DETAILED_RECORD_TYPE p_RecordType) const {
        return OPTIONS->DetailedOutput() ? LOGGING->LogBSEDetailedOutput(this, p_Id, p_RecordType) : true;
    }
    
    bool PrintDoubleCompactObjects(const DCO_RECORD_TYPE p_RecordType = DCO_RECORD_TYPE::DEFAULT) const {
        return LOGGING->LogDoubleCompactObject(this, p_RecordType);
    }
    
    bool PrintCommonEnvelope(const CE_RECORD_TYPE p_RecordType = CE_RECORD_TYPE::DEFAULT) const {
        return LOGGING->LogCommonEnvelope(this, p_RecordType);
    }

    // Write the current CBD event through the standard BSE CBD logfile.
    bool PrintCircumbinaryDisk() const {
        return LOGGING->LogCircumbinaryDisk(this);
    }
    
    bool PrintPulsarEvolutionParameters(const BSE_PULSAR_RECORD_TYPE p_RecordType) const {
        return OPTIONS->EvolvePulsars() ? LOGGING->LogBSEPulsarEvolutionParameters(this, p_RecordType) : true;
    }
    
    bool PrintSupernovaDetails(const BSE_SN_RECORD_TYPE p_RecordType = BSE_SN_RECORD_TYPE::DEFAULT) const {
        return LOGGING->LogBSESupernovaDetails(this, p_RecordType);
    }
    
    /*
     * Functor for MassLossToFitInsideRocheLobe()
     *
     *
     * Constructor: initialise the class
     * template <class T> RadiusEqualsRocheLobeFunctor(BaseBinaryStar *p_Binary, BinaryConstituentStar *p_Donor, BinaryConstituentStar *p_Accretor, double p_FractionAccreted, double p_Dt, ERROR *p_Error)
     *
     * @param   [IN]    p_Binary                    (Pointer to) The binary star under examination
     * @param   [IN]    p_Donor                     (Pointer to) The star donating mass
     * @param   [IN]    p_Accretor                  (Pointer to) The star accreting mass
     * @param   [IN]    p_FractionAccreted          The fraction of the donated mass accreted by the accretor (if known in advance, otherwise zero)
     * @param   [IN]    p_Dt                        Time step duration (relevant for nuclear timescale mass transfer)
     * @param   [IN]    p_Error                     (Address of variable to record) Error encountered in functor
     * 
     * Function: calculate radius difference after mass loss
     * T RadiusEqualsRocheLobeFunctor(double const& p_dM)
     * 
     * @param   [IN]    p_dM                        Mass to be donated
     * @return                                      Difference between star's Roche Lobe radius and radius after mass loss
     */    
    template <class T>
    struct RadiusEqualsRocheLobeFunctor {
        RadiusEqualsRocheLobeFunctor(BaseBinaryStar *p_Binary, BinaryConstituentStar *p_Donor, BinaryConstituentStar *p_Accretor, double p_FractionAccreted, double p_Dt, ERROR *p_Error) {
            m_Binary           = p_Binary;
            m_Donor            = p_Donor;
            m_Accretor         = p_Accretor;
            m_Error            = p_Error;
            m_FractionAccreted = p_FractionAccreted;
            m_Dt               = p_Dt;
        }
        T operator()(double const& p_dM) {

            if (p_dM >= m_Donor->Mass()) {                  // can't remove more than the donor's mass
                *m_Error = ERROR::TOO_MANY_RLOF_ITERATIONS; // set error
                return 1000.0 * ROOT_ABS_TOLERANCE;         // arbitrary value to indicate no (sensible) solution found
            }

            double donorMass     = m_Donor->Mass();
            double accretorMass  = m_Accretor->Mass();
            // use stale value of accretor RL radius -- this is only relevant for nuclear timescale MT, when the change in accretor RL radius should be small
            double accretorRLradius = CalculateRocheLobeRadius_Static(accretorMass, donorMass) * AU_TO_RSOL * m_Binary->SemiMajorAxis() * (1.0 - m_Binary->Eccentricity());
            
            // beta is the actual accretion efficiency; if p_FractionAccreted is negative (placeholder
            // for nuclear timescale accretion efficiency, for which the total accretion mass over the
            // duration of the timestep is known), then must estimate it on the fly for consistency
            double beta = m_FractionAccreted;
            if (utils::Compare(beta, 0.0) < 0) {
                std::tie(std::ignore, beta) = m_Accretor->CalculateMassAcceptanceRate(p_dM / m_Dt,
                                              m_Accretor->CalculateThermalMassAcceptanceRate(accretorRLradius), 
                                              m_Donor->IsOneOf(He_RICH_TYPES));
            }
            
            double semiMajorAxis = m_Binary->CalculateMassTransferOrbit(donorMass, -p_dM , *m_Accretor, beta, false);
            double RLRadius      = semiMajorAxis * (1.0 - m_Binary->Eccentricity()) * CalculateRocheLobeRadius_Static(donorMass - p_dM, accretorMass + (beta * p_dM)) * AU_TO_RSOL;
            
            double radiusAfterMassLoss = m_Donor->CalculateRadiusOnMassChange(-p_dM);
            
            return (RLRadius - radiusAfterMassLoss);
        }
    private:
        BaseBinaryStar        *m_Binary;
        BinaryConstituentStar *m_Donor;
        BinaryConstituentStar *m_Accretor;
        ERROR                 *m_Error;
        double                 m_FractionAccreted;
        double                 m_Dt;
    };


    double MassLossToFitInsideRocheLobe(BaseBinaryStar *p_Binary, BinaryConstituentStar *p_Donor, BinaryConstituentStar *p_Accretor, double p_FractionAccreted, double p_MaximumAccretedMass);
    
    double OmegaAfterSynchronisation(const double p_M1, const double p_M2, const double p_I1, const double p_I2, const double p_Ltot, const double p_Guess);
    
};

#endif // __BaseBinaryStar_h__
