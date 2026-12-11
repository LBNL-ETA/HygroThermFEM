#include <memory>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "SlabCreator.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

using HygroThermFEM::Nodes;
using HygroThermFEM::SimulationProperties;

class MultiDomain_2D_ExcludeLiquidTransport_1 : public testing::Test
{
protected:
    void SetUp() override
    {
        constexpr auto relaxationParameter{0.8};
        constexpr auto errorTolerance{1e-5};
        constexpr auto numberOfIterations{20u};
        SimulationProperties::Instance().setIterationParameters(
          relaxationParameter, errorTolerance, numberOfIterations);
    }

    void TearDown() override
    {
        SimulationProperties::Instance().reset();
    }
};

TEST_F(MultiDomain_2D_ExcludeLiquidTransport_1, TestExample_1)
{
    constexpr auto excludeWaterLiquidTransportation{true};
    constexpr auto excludeHeatOfEvaporation{false};
    constexpr auto excludeCapillaryConduction{false};
    constexpr auto excludeVaporDiffusionConduction{false};
    constexpr auto thermalConductivityMoistureAndTemperatureDependent{false};

    SimulationProperties::Instance().setCalculationParameters(
      excludeWaterLiquidTransportation,
      excludeHeatOfEvaporation,
      excludeCapillaryConduction,
      excludeVaporDiffusionConduction,
      thermalConductivityMoistureAndTemperatureDependent);

    HygroThermFEM::MultiDomain multiDomain;

    const auto & material = multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

    constexpr HygroThermFEM::State state({
        .temperature = 0.0,
        .humidity = 0.99,
        .pressure = 101325.0,
        .liquidPercent = 1.0
    });

    TestHelper::SlabBuilder(multiDomain)
        .gridXCoordinates({0, 0.05, 0.1})
        .height(0.05)
        .material(material.name())
        .state(state)
        .startCorner(TestHelper::StartCorner::BottomRight)
        .direction(TestHelper::Direction::CounterClockwise)
        .build();

    /// Create Boundary Conditions
    constexpr auto hc = 5.0;
    constexpr auto airTemperature = 10.0;
    constexpr auto humidity = 0.0;

    const HygroThermFEM::FixedBCHCCoefficients bcCoeff{airTemperature, hc, humidity};

    multiDomain.createBC_FixedHc(1, 2, bcCoeff);
    multiDomain.createBC_FixedHc(5, 6, bcCoeff);

    constexpr auto dTime = 3600;
    constexpr auto nSteps = 24;

    auto temperatures = multiDomain.nodes().properties(HygroThermFEM::Variable::temperature);
    auto humidities = multiDomain.nodes().properties(HygroThermFEM::Variable::humidity);
    std::vector<std::vector<double>> temperatureSolution;
    std::vector<std::vector<double>> waterContentSolution;

    for(auto i = 0; i < nSteps; ++i)
    {
        auto aSolution = multiDomain.transient(temperatures, humidities, dTime);
        temperatureSolution.push_back(aSolution.temperature);
        waterContentSolution.push_back(aSolution.waterContent);
        temperatures = aSolution.temperature;
        humidities = aSolution.humidity;
    }

    std::vector<std::vector<double>> correctWaterContentSolution{{60.4339629196, 60.4339629196, 62.9999475132, 62.9999475132, 60.4339629196, 60.4339629196},
 {57.8436520292, 57.8436520292, 62.9999158935, 62.9999158935, 57.8436520292, 57.8436520292},
 {55.2396383222, 55.2396383222, 62.9998238789, 62.9998238789, 55.2396383222, 55.2396383222},
 {52.626401479, 52.626401479, 62.9996608633, 62.9996608633, 52.626401479, 52.626401479},
 {50.0068973638, 50.0068973638, 62.9994266234, 62.9994266235, 50.0068973638, 50.0068973638},
 {47.3833917728, 47.3833917728, 62.9991221665, 62.9991221665, 47.3833917728, 47.3833917728},
 {44.7576778316, 44.7576778316, 62.9987485689, 62.9987485689, 44.7576778316, 44.7576778316},
 {42.1311808243, 42.1311808243, 62.998308362, 62.9983083625, 42.1311808247, 42.1311808251},
 {39.5050325689, 39.5050325689, 62.9978025612, 62.9978025617, 39.5050325693, 39.505032571},
 {36.8801302358, 36.8801302358, 62.9972319935, 62.9972319935, 36.8801302358, 36.880130238},
 {34.2571837346, 34.2571837346, 62.9965973313, 62.9965973313, 34.2571837346, 34.2571837367},
 {31.6367538894, 31.6367538894, 62.9958991162, 62.9958991162, 31.6367538894, 31.6367538915},
 {29.0192830949, 29.0192830949, 62.9951377819, 62.9951377819, 29.0192830953, 29.0192830975},
 {26.4051198576, 26.4051198576, 62.9943136742, 62.9943136738, 26.405119858, 26.4051198602},
 {23.7993457785, 23.7993457785, 62.9933891639, 62.9933891643, 23.7993457788, 23.7993457812},
 {21.2072413293, 21.2072413293, 62.9923215781, 62.9923215795, 21.2072413301, 21.2072413325},
 {18.6280145359, 18.6280145359, 62.9911124344, 62.9911124348, 18.6280145366, 18.6280145385},
 {16.1185658945, 16.1185658938, 62.9893087641, 62.9893087613, 16.1185658952, 16.118565897},
 {13.7686109516, 13.7686109503, 62.9861633255, 62.9861633322, 13.7686109519, 13.7686109537},
 {11.5746794299, 11.5746794287, 62.9816046693, 62.981604678, 11.5746794301, 11.5746794318},
 {9.58680484466, 9.58680484347, 62.9751409714, 62.97514098, 9.58680484472, 9.5868048464},
 {7.79015672854, 7.7901567274, 62.9667661425, 62.9667661523, 7.79015672848, 7.79015673007},
 {6.18350851925, 6.18350851833, 62.956380953, 62.9563809871, 6.18350851926, 6.18350852078},
 {4.80782747672, 4.80782747593, 62.9435612982, 62.9435613261, 4.8078274766, 4.80782747795}};

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);
    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{0.167667788829, 0.167667788829, 0.115395091442, 0.115395091442, 0.167667788829, 0.167667788829},
 {0.279187675385, 0.279187675385, 0.228181209743, 0.228181209743, 0.279187675385, 0.279187675385},
 {0.367078064138, 0.367078064138, 0.323855429821, 0.323855429821, 0.367078064138, 0.367078064138},
 {0.439480366624, 0.439480366624, 0.403515733083, 0.403515733083, 0.439480366624, 0.439480366624},
 {0.500076297497, 0.500076297497, 0.47004644605, 0.47004644605, 0.500076297497, 0.500076297497},
 {0.551367328078, 0.551367328078, 0.526072847867, 0.526072847867, 0.551367328078, 0.551367328078},
 {0.595283902536, 0.595283902536, 0.573744837292, 0.573744837292, 0.595283902536, 0.595283902536},
 {0.633356097216, 0.633356097216, 0.614787644037, 0.614787644037, 0.633356097216, 0.633356097216},
 {0.666801502009, 0.666801502009, 0.650578421015, 0.650578421015, 0.666801502008, 0.666801502007},
 {0.696588587257, 0.696588587257, 0.68221391075, 0.682213910751, 0.696588587257, 0.696588587255},
 {0.723486707509, 0.723486707509, 0.710566079665, 0.710566079665, 0.723486707509, 0.723486707507},
 {0.748106217426, 0.748106217426, 0.736327163651, 0.736327163651, 0.748106217426, 0.748106217424},
 {0.770930695054, 0.770930695054, 0.760045956894, 0.760045956894, 0.770930695053, 0.770930695052},
 {0.792342786821, 0.792342786821, 0.782156962979, 0.782156962979, 0.79234278682, 0.792342786818},
 {0.81539695946, 0.81539695946, 0.804900213958, 0.804900213958, 0.815396959458, 0.815396959454},
 {0.842505165808, 0.842505165808, 0.830636834196, 0.830636834196, 0.842505165805, 0.842505165801},
 {0.872184348687, 0.872184348687, 0.859076786106, 0.859076786106, 0.872184348685, 0.872184348681},
 {0.937162450461, 0.937162450474, 0.912719305842, 0.912719305843, 0.937162450437, 0.937162450405},
 {1.08049538105, 1.08049538107, 1.02828337226, 1.02828337226, 1.08049538102, 1.08049538099},
 {1.28144460111, 1.28144460115, 1.20279526976, 1.20279526976, 1.28144460109, 1.28144460103},
 {1.56059066189, 1.56059066193, 1.44951351262, 1.44951351262, 1.56059066186, 1.56059066181},
 {1.89403193424, 1.89403193428, 1.75599784904, 1.75599784904, 1.89403193422, 1.89403193415},
 {2.27398922333, 2.27398922337, 2.11299886923, 2.11299886923, 2.27398922331, 2.27398922325},
 {2.71836702588, 2.71836702594, 2.5300408479, 2.5300408479, 2.71836702586, 2.71836702576}};

    TestHelper::dumpGolden("correctTemperatureSolution", temperatureSolution);
    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}
