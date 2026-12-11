#include <memory>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "SlabCreator.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

TEST(MultiDomain_2D_ASHRAEOutsideHc_MultiTimestepBC, TestExample_1)
{
    HygroThermFEM::MultiDomain multiDomain;

    constexpr HygroThermFEM::State state({
        .temperature = 0.0,
        .humidity = 0.0,
        .pressure = 101325.0,
        .liquidPercent = 1.0
    });

    const auto & material = multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

    TestHelper::SlabBuilder(multiDomain)
        .gridXCoordinates({0, 0.05, 0.1})
        .height(0.05)
        .material(material.name())
        .state(state)
        .startCorner(TestHelper::StartCorner::BottomRight)
        .direction(TestHelper::Direction::CounterClockwise)
        .build();

    /// Create Boundary Conditions

    // Variable boundary conditions (temperature, humidity and wind speed) over ten timesteps.
    const std::vector<HygroThermFEM::ASHRAEOutsideCoefficients> bcCoeff{{20.0, 0.6, 3},
                                                                       {20.0, 0.5, 3},
                                                                       {20.0, 0.4, 3},
                                                                       {20.0, 0.3, 4},
                                                                       {20.0, 0.2, 4.2},
                                                                       {18.0, 0.2, 4.6},
                                                                       {16.0, 0.2, 5},
                                                                       {14.0, 0.2, 5.3},
                                                                       {12.0, 0.2, 5.5},
                                                                       {10.0, 0.2, 5.9}};

    multiDomain.createBC_ASHRAEOutsideHc(1, 2, bcCoeff);

    constexpr auto dTime = 3600;
    constexpr auto nSteps = 10;

    const auto results = multiDomain.transientMultiStep(dTime, nSteps);

    std::vector<std::vector<double>> correctWaterContentSolution{{11.9962261216, 11.9962261216, 0.00825012218566, 0.00825012218566, 1.60103946034e-05, 1.60103946034e-05},
 {12.744037619, 12.7440376189, 0.0273255122042, 0.0273255122043, 9.78813900428e-05, 9.78813900427e-05},
 {10.7593183844, 10.7593183843, 0.0459296196087, 0.0459296196085, 0.000270203539588, 0.000270203539589},
 {7.42872013749, 7.42872013739, 0.0613425787359, 0.0613425787357, 0.000531153450458, 0.000531153450458},
 {4.32600087513, 4.32600087503, 0.0722891470235, 0.0722891470228, 0.000868833605301, 0.000868833605302},
 {3.03302673473, 3.03302673511, 0.0802917042791, 0.0802917042746, 0.00127345208065, 0.00127345208066},
 {2.40337319389, 2.40337319403, 0.0867248385392, 0.0867248385347, 0.00173408638594, 0.00173408638596},
 {2.06818372184, 2.06818372194, 0.0920812409198, 0.0920812409155, 0.00223136830844, 0.00223136830847},
 {1.87163669914, 1.87163669916, 0.0966113000546, 0.0966113000518, 0.0027434357923, 0.00274343579233},
 {1.74506642459, 1.7450664246, 0.100465709526, 0.100465709523, 0.00325069023344, 0.00325069023347}};

    TestHelper::dumpGolden("correctWaterContentSolution", results.moisture.values);
    TestHelper::expectNear(correctWaterContentSolution, results.moisture.values, 1e-6);

    const std::vector<double> correctHumidityError{3.4750583411e-07, 8.49726482502e-09, 1.17785608477e-07, 3.06486215658e-07, 5.80309304033e-07, 5.24594752696e-07, 2.18784684368e-07, 1.6376842944e-09, 1.32118973887e-07, 2.24575260799e-07};
    TestHelper::dumpGolden("correctHumidityError", results.moisture.errors);
    TestHelper::expectNear(correctHumidityError, results.moisture.errors, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{11.4659216553, 11.4659216553, 5.95440679082, 5.95440679082, 4.45645494997, 4.45645494997},
 {12.4838987338, 12.4838987338, 9.15788260631, 9.15788260631, 7.97515929762, 7.97515929762},
 {12.9863963887, 12.9863963887, 11.0023035321, 11.0023035321, 10.2408227031, 10.2408227031},
 {13.8950583509, 13.8950583509, 12.4152965779, 12.4152965779, 11.8683700166, 11.8683700166},
 {14.8000990844, 14.8000990844, 13.5903224686, 13.5903224686, 13.1572808062, 13.1572808062},
 {15.3120902576, 15.3120902574, 14.4340278252, 14.4340278252, 14.1130280092, 14.1130280092},
 {15.1080324083, 15.1080324081, 14.74699667, 14.7469966701, 14.5877398116, 14.5877398116},
 {14.3658196592, 14.3658196592, 14.5321157049, 14.5321157049, 14.5463694982, 14.5463694982},
 {13.2507596268, 13.2507596268, 13.871586745, 13.871586745, 14.0416189332, 14.0416189332},
 {11.8441991988, 11.8441991988, 12.8432665526, 12.8432665526, 13.1450171755, 13.1450171755}};

    TestHelper::dumpGolden("correctTemperatureSolution", results.temperature.values);
    TestHelper::expectNear(correctTemperatureSolution, results.temperature.values, 1e-6);

    const std::vector<double> correctTemperatureError{3.42059139311e-07, 1.75092768137e-07, 1.05556173655e-07, 6.61068989862e-08, 5.6535021023e-08, 4.22361943932e-08, 1.61507932888e-08, 1.22439934249e-08, 4.02549209957e-08, 6.90086771727e-08};
    TestHelper::dumpGolden("correctTemperatureError", results.temperature.errors);
    TestHelper::expectNear(correctTemperatureError, results.temperature.errors, 1e-6);
}
