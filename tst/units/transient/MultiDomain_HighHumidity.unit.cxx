#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "TestMaterials.hxx"
#include "TestHelpers.hxx"
#include "ObserveSimulationProgress.hxx"

using HygroThermFEM::Nodes;

TEST(MultiDomain_HighHumidity, TestExample_1)
{
    SCOPED_TRACE("Begin Test: Simple two elements example with moisture transfer.");

    HygroThermFEM::MultiDomain multiDomain;

    std::vector<double> gridXCoordinates{0.15, 0.05, 0.00};

    constexpr HygroThermFEM::State state(
      {.temperature = 0.0, .humidity = 0.999, .pressure = 101325.0, .liquidPercent = 1.0});

    for(auto val : gridXCoordinates)
    {
        multiDomain.nodes().createNode({.x = val, .y = 0.05, .state = state});
        multiDomain.nodes().createNode({.x = val, .y = 0.00, .state = state});
    }

    const auto & material =
      multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

    TestHelper::ObserveSimulationProgress progressThermal;
    multiDomain.subscribeThermal(&progressThermal);

    TestHelper::ObserveSimulationProgress progressMoisture;
    multiDomain.subscribeMoisture(&progressMoisture);

    /// Create elements
    for(size_t i = 1; i <= (multiDomain.nodes().maxIndex() - 2) / 2; ++i)
    {
        const auto node1 = 2u * i + 1u;
        const auto node2 = 2u * i + 2u;
        const auto node3 = 2u * i;
        const auto node4 = 2u * i - 1u;
        multiDomain.createElement({.node1 = node2,
                                   .node2 = node3,
                                   .node3 = node4,
                                   .node4 = node1,
                                   .material = material.name()});
    }

    // Create Boundary Conditions
    constexpr auto hc = 10.0;
    constexpr auto airTemperature = 20.0;
    constexpr auto airHumidity = 1.0;

    const HygroThermFEM::FixedBCHCCoefficients bcCoeff{airTemperature, hc, airHumidity};

    multiDomain.createBC_FixedHc(5, 6, bcCoeff);

    const auto results = multiDomain.transientMultiStep(3600, 10);

    const std::vector<double> correctHumidityError{5.333920128e-11, 3.9429092458e-11, 3.00800323585e-11, 2.26720363206e-11, 1.70087487718e-11, 1.26860464956e-11, 9.42219991261e-12, 6.9879739942e-12, 5.17303873514e-12, 3.81262555129e-12};
    const std::vector<std::vector<double>> correctWaterContentSolution{{120.007118452, 120.007118452, 120.378740371, 120.378740371, 133.039057851, 133.039057851},
 {120.027993043, 120.027993043, 121.069217765, 121.069217765, 141.287570221, 141.287570221},
 {120.067721479, 120.067721479, 122.028841015, 122.028841015, 146.821509827, 146.821509827},
 {120.13054353, 120.13054353, 123.207873212, 123.207873212, 150.525721292, 150.525721292},
 {120.219118777, 120.219118777, 124.514505558, 124.514505558, 152.925584003, 152.925584003},
 {120.334778211, 120.334778211, 125.874598345, 125.874598345, 154.373741666, 154.373741666},
 {120.478115773, 120.478115773, 127.230375015, 127.230375015, 155.136466666, 155.136466666},
 {120.648594405, 120.648594405, 128.539358907, 128.539358907, 155.417665336, 155.417665336},
 {120.84493066, 120.84493066, 129.774076707, 129.774076707, 155.365882478, 155.365882478},
 {121.065335624, 121.065335624, 130.918860225, 130.918860225, 155.086799535, 155.086799535}};

    TestHelper::dumpGolden("correctHumidityError", results.moisture.errors);
    TestHelper::expectNear(correctHumidityError, results.moisture.errors, 1e-6);
    TestHelper::dumpGolden("correctWaterContentSolution", results.moisture.values);
    TestHelper::expectNear(correctWaterContentSolution, results.moisture.values, 1e-6);

    const std::vector<double> correctTemperatureError{6.43875034159e-07, 2.02364294875e-07, 1.28069088556e-07, 9.92232668881e-08, 8.10413391032e-08, 6.75465782215e-08, 5.69209860495e-08, 4.83170311278e-08, 4.12362575912e-08, 3.53463292768e-08};
    const std::vector<std::vector<double>> correctTemperatureSolution{{0.81057555617, 0.81057555617, 2.64474060989, 2.64474060989, 8.06310031274, 8.06310031274},
 {2.1391283065, 2.1391283065, 5.14559387469, 5.14559387469, 10.9125761163, 10.9125761163},
 {3.68552590387, 3.68552590387, 7.18615087233, 7.18615087233, 12.4226213383, 12.4226213383},
 {5.26889153427, 5.26889153427, 8.85516886461, 8.85516886461, 13.505927122, 13.505927122},
 {6.79397686207, 6.79397686207, 10.2506818967, 10.2506818967, 14.374026719, 14.374026719},
 {8.21540627618, 8.21540627618, 11.4397980739, 11.4397980739, 15.0978978485, 15.0978978485},
 {9.5152585893, 9.5152585893, 12.4664952871, 12.4664952871, 15.7132687034, 15.7132687034},
 {10.6902884139, 10.6902884139, 13.3606366922, 13.3606366922, 16.2425232583, 16.2425232583},
 {11.7448068614, 11.7448068614, 14.1436094415, 14.1436094415, 16.7011458935, 16.7011458935},
 {12.6867510057, 12.6867510057, 14.831577765, 14.831577765, 17.100543836, 17.100543836}};

    TestHelper::dumpGolden("correctTemperatureError", results.temperature.errors);
    TestHelper::expectNear(correctTemperatureError, results.temperature.errors, 1e-6);
    TestHelper::dumpGolden("correctTemperatureSolution", results.temperature.values);
    TestHelper::expectNear(correctTemperatureSolution, results.temperature.values, 1e-6);

    // Checking number of iterations within subiterations
    EXPECT_EQ(progressMoisture.calls(), (std::vector<unsigned>{}));
    EXPECT_EQ(progressThermal.calls(), (std::vector<unsigned>{}));
}

TEST(MultiDomain_HighHumidity, HighHumidityAndTemperature)
{
    SCOPED_TRACE("Begin Test: Simple two elements example with moisture transfer.");

    HygroThermFEM::MultiDomain multiDomain;

    const std::vector gridXCoordinates{0.15, 0.05, 0.00};

    constexpr HygroThermFEM::State state({
        .temperature = 30.0,
        .humidity = 0.9999,
        .pressure = 101325.0,
        .liquidPercent = 1.0
    });

    for(auto val : gridXCoordinates)
    {
        multiDomain.nodes().createNode({.x = val, .y = 0.05, .state = state});
        multiDomain.nodes().createNode({.x = val, .y = 0.00, .state = state});
    }

    const auto & material =
      multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

    TestHelper::ObserveSimulationProgress progressThermal;
    multiDomain.subscribeThermal(&progressThermal);

    TestHelper::ObserveSimulationProgress progressMoisture;
    multiDomain.subscribeMoisture(&progressMoisture);

    /// Create elements
    for(size_t i = 1; i <= (multiDomain.nodes().maxIndex() - 2) / 2; ++i)
    {
        const auto node1 = 2u * i + 1u;
        const auto node2 = 2u * i + 2u;
        const auto node3 = 2u * i;
        const auto node4 = 2u * i - 1u;
        multiDomain.createElement({.node1 = node2,
                                   .node2 = node3,
                                   .node3 = node4,
                                   .node4 = node1,
                                   .material = material.name()});
    }

    // Create Boundary Conditions
    constexpr auto hc = 10.0;
    constexpr auto airTemperature = 20.0;
    constexpr auto airHumidity = 1.0;

    const HygroThermFEM::FixedBCHCCoefficients bcCoeff{airTemperature, hc, airHumidity};

    multiDomain.createBC_FixedHc(5, 6, bcCoeff);

    const auto results = multiDomain.transientMultiStep(3600, 10);

    const std::vector<double> correctHumidityError{1.06016041618e-11, 1.23795235601e-11, 9.87292738928e-12, 8.03501126772e-12, 6.68248483932e-12, 5.63185611634e-12, 4.78394472475e-12, 4.08798278235e-12, 3.50262925444e-12, 3.00449419731e-12};
    const std::vector<std::vector<double>> correctWaterContentSolution{{173.763212332, 173.763212332, 172.549573517, 172.549573517, 163.1818968, 163.1818968},
 {173.406233565, 173.406233565, 171.402591221, 171.402591221, 162.271834337, 162.271834337},
 {172.981537887, 172.981537887, 170.408606306, 170.408606306, 161.230530832, 161.230530832},
 {172.520235404, 172.520235404, 169.53549616, 169.53549616, 160.585881835, 160.585881835},
 {172.045120064, 172.045120064, 168.768749023, 168.768749023, 160.184944646, 160.184944646},
 {171.570652918, 171.570652918, 168.094021441, 168.094021441, 159.948441985, 159.948441985},
 {171.105785342, 171.105785342, 167.498882971, 167.498882971, 159.827396296, 159.827396296},
 {170.651363795, 170.651363795, 166.975689146, 166.975689146, 159.790749599, 159.790749599},
 {170.210361954, 170.210361954, 166.515757856, 166.515757856, 159.81691381, 159.81691381},
 {169.785756907, 169.785756907, 166.111015535, 166.111015535, 159.889869723, 159.889869723}};

    TestHelper::dumpGolden("correctHumidityError", results.moisture.errors);
    TestHelper::expectNear(correctHumidityError, results.moisture.errors, 1e-6);
    TestHelper::dumpGolden("correctWaterContentSolution", results.moisture.values);
    TestHelper::expectNear(correctWaterContentSolution, results.moisture.values, 1e-6);

    const std::vector<double> correctTemperatureError{1.42838318923e-08, 2.42652758843e-08, 2.22216465952e-08, 2.04773897517e-08, 1.87810745893e-08, 1.7165444532e-08, 1.56465567859e-08, 1.42297911851e-08, 1.29183051003e-08, 1.17105531435e-08};
    const std::vector<std::vector<double>> correctTemperatureSolution{{29.5088145552, 29.5088145552, 28.1845539326, 28.1845539326, 23.8411216109, 23.8411216109},
 {28.8286234587, 28.8286234587, 27.0023100374, 27.0023100374, 23.7091462414, 23.7091462414},
 {28.0823506625, 28.0823506625, 26.082049288, 26.082049288, 23.2298520489, 23.2298520489},
 {27.3361887101, 27.3361887101, 25.3391604509, 25.3391604509, 22.8473411323, 22.8473411323},
 {26.6238621895, 26.6238621895, 24.720065994, 24.720065994, 22.5256084155, 22.5256084155},
 {25.9610297389, 25.9610297389, 24.1919427465, 24.1919427465, 22.2492910946, 22.2492910946},
 {25.3534350027, 25.3534350027, 23.7339605201, 23.7339605201, 22.0083627324, 22.0083627324},
 {24.8015739547, 24.8015739547, 23.3323883447, 23.3323883447, 21.796148348, 21.796148348},
 {24.3031381104, 24.3031381104, 22.9776607759, 22.9776607759, 21.607958102, 21.607958102},
 {23.8545094666, 23.8545094666, 22.6627779936, 22.6627779936, 21.4403371199, 21.4403371199}};

    TestHelper::dumpGolden("correctTemperatureError", results.temperature.errors);
    TestHelper::expectNear(correctTemperatureError, results.temperature.errors, 1e-6);
    TestHelper::dumpGolden("correctTemperatureSolution", results.temperature.values);
    TestHelper::expectNear(correctTemperatureSolution, results.temperature.values, 1e-6);

    // Checking number of iterations within subiterations
    EXPECT_EQ(progressMoisture.calls(), (std::vector<unsigned>{}));
    EXPECT_EQ(progressThermal.calls(), (std::vector<unsigned>{}));
}

TEST(MultiDomain_HighHumidity, ExtremeHumidityAndTemperature)
{
    SCOPED_TRACE("Begin Test: Simple two elements example with moisture transfer.");

    HygroThermFEM::MultiDomain multiDomain;

    std::vector<double> gridXCoordinates{0.15, 0.05, 0.00};

    constexpr HygroThermFEM::State state({
        .temperature = 80.0,
        .humidity = 0.9999,
        .pressure = 101325.0,
        .liquidPercent = 1.0
    });

    for(auto val : gridXCoordinates)
    {
        multiDomain.nodes().createNode({.x = val, .y = 0.05, .state = state});
        multiDomain.nodes().createNode({.x = val, .y = 0.00, .state = state});
    }

    const auto & material =
      multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

    TestHelper::ObserveSimulationProgress progressThermal;
    multiDomain.subscribeThermal(&progressThermal);

    TestHelper::ObserveSimulationProgress progressMoisture;
    multiDomain.subscribeMoisture(&progressMoisture);

    /// Create elements
    for(size_t i = 1; i <= (multiDomain.nodes().maxIndex() - 2) / 2; ++i)
    {
        const auto node1 = 2u * i + 1u;
        const auto node2 = 2u * i + 2u;
        const auto node3 = 2u * i;
        const auto node4 = 2u * i - 1u;
        multiDomain.createElement({.node1 = node2,
                                   .node2 = node3,
                                   .node3 = node4,
                                   .node4 = node1,
                                   .material = material.name()});
    }

    // Create Boundary Conditions
    constexpr auto hc = 10.0;
    constexpr auto airTemperature = 20.0;
    constexpr auto airHumidity = 1.0;

    const HygroThermFEM::FixedBCHCCoefficients bcCoeff{airTemperature, hc, airHumidity};

    multiDomain.createBC_FixedHc(5, 6, bcCoeff);

    const auto results = multiDomain.transientMultiStep(3600, 10);

    const std::vector<double> correctHumidityError{3.53431214489e-08, 1.26080986e-08, 1.64753348518e-09, 1.47178708122e-10, 2.89116337653e-10, 7.55113726655e-11, 1.50653044414e-10, 2.04702251881e-10, 2.33291287903e-10, 2.62161370207e-10};
    const std::vector<std::vector<double>> correctWaterContentSolution{{169.451336313, 169.451336313, 117.924902919, 117.924902918, 16.2613423878, 16.2613423878},
 {164.843338056, 164.843338057, 113.620679567, 113.620679567, 57.4536981375, 57.4536981374},
 {161.1072999, 161.107299901, 112.610905665, 112.610905665, 67.4395167595, 67.4395167595},
 {157.631021698, 157.631021698, 111.020309305, 111.020309305, 61.9487508392, 61.9487508392},
 {154.374709764, 154.374709764, 109.458277173, 109.458277173, 60.9377002941, 60.9377002941},
 {151.319494097, 151.319494097, 107.95445673, 107.95445673, 59.8037461557, 59.8037461556},
 {148.483556422, 148.483556422, 106.647627343, 106.647627343, 59.2250384197, 59.2250384197},
 {145.869825397, 145.869825397, 105.530517987, 105.530517987, 58.8455742473, 58.8455742473},
 {143.441427763, 143.441427763, 104.602886838, 104.602886838, 58.6636535036, 58.6636535036},
 {141.126791933, 141.126791933, 103.870331466, 103.870331466, 58.6604049594, 58.6604049594}};

    TestHelper::dumpGolden("correctHumidityError", results.moisture.errors);
    TestHelper::expectNear(correctHumidityError, results.moisture.errors, 1e-6);
    TestHelper::dumpGolden("correctWaterContentSolution", results.moisture.values);
    TestHelper::expectNear(correctWaterContentSolution, results.moisture.values, 1e-6);

    const std::vector<double> correctTemperatureError{1.66306114818e-06, 2.54815973605e-08, 9.65247367521e-08, 4.93574772744e-08, 5.50986035684e-08, 4.73885597265e-08, 4.40969017903e-08, 4.02965670315e-08, 3.69344831895e-08, 3.37206417647e-08};
    const std::vector<std::vector<double>> correctTemperatureSolution{{69.5237647077, 69.5237647077, 42.6349198042, 42.6349198042, -40.675297895, -40.675297895},
 {60.7421816163, 60.7421816163, 38.7905193229, 38.7905193229, 20.5733179786, 20.5733179786},
 {54.4939719834, 54.4939719834, 38.9261534486, 38.9261534486, 30.9622499755, 30.9622499755},
 {49.5941944854, 49.5941944854, 37.3979031065, 37.3979031065, 28.4105283817, 28.4105283817},
 {45.6502950563, 45.6502950563, 35.8685366668, 35.8685366668, 28.1809065273, 28.1809065273},
 {42.3620325406, 42.3620325406, 34.2436248549, 34.2436248549, 27.2912605414, 27.2912605414},
 {39.5676485014, 39.5676485014, 32.706048572, 32.706048572, 26.580144131, 26.580144131},
 {37.1608939333, 37.1608939333, 31.2850569555, 31.2850569555, 25.8856002272, 25.8856002272},
 {35.0718926704, 35.0718926704, 29.9995913808, 29.9995913808, 25.2557619266, 25.2557619266},
 {33.2507618086, 33.2507618086, 28.8493538563, 28.8493538563, 24.6844317843, 24.6844317843}};

    TestHelper::dumpGolden("correctTemperatureError", results.temperature.errors);
    TestHelper::expectNear(correctTemperatureError, results.temperature.errors, 1e-6);
    TestHelper::dumpGolden("correctTemperatureSolution", results.temperature.values);
    TestHelper::expectNear(correctTemperatureSolution, results.temperature.values, 1e-6);

    // Checking number of iterations within subiterations
    EXPECT_EQ(progressMoisture.calls(), (std::vector<unsigned>{}));
    EXPECT_EQ(progressThermal.calls(), (std::vector<unsigned>{}));
}
