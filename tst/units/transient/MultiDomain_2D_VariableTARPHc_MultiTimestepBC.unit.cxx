#include <memory>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "SlabCreator.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

TEST(MultiDomain_2D_VariableTARPHc_MultiTimestepBC, TestExample_1)
{
    HygroThermFEM::MultiDomain multiDomain;

    const auto & material =
      multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

    constexpr HygroThermFEM::State state(
      {.temperature = 0.0, .humidity = 0.0, .pressure = 101325.0, .liquidPercent = 1.0});

    TestHelper::SlabBuilder(multiDomain)
      .gridXCoordinates({0, 0.05, 0.1})
      .height(0.05)
      .material(material.name())
      .state(state)
      .startCorner(TestHelper::StartCorner::BottomRight)
      .direction(TestHelper::Direction::CounterClockwise)
      .build();

    /// Create Boundary Conditions

    // Variable boundary conditions (temperature and humidity) over ten timesteps.
    const std::vector<HygroThermFEM::TARPCoefficients> bcCoeff{{20.0, 0.6},
                                                               {20.0, 0.5},
                                                               {20.0, 0.4},
                                                               {20.0, 0.3},
                                                               {20.0, 0.2},
                                                               {18.0, 0.2},
                                                               {16.0, 0.2},
                                                               {14.0, 0.2},
                                                               {12.0, 0.2},
                                                               {10.0, 0.2}};

    const auto surfaceTilt{90.0};

    multiDomain.createBC_TARPHc(1, 2, bcCoeff, surfaceTilt);

    constexpr auto dTime = 3600;
    constexpr auto nSteps = 10;

    auto temperatures = multiDomain.nodes().properties(HygroThermFEM::Variable::temperature);
    auto humidities = multiDomain.nodes().properties(HygroThermFEM::Variable::humidity);
    std::vector<std::vector<double>> temperatureSolution;
    std::vector<std::vector<double>> waterContentSolution;
    size_t timestepIndex{0u};

    for(auto i = 0; i < nSteps; ++i)
    {
        auto aSolution = multiDomain.transient(temperatures, humidities, dTime, timestepIndex);
        temperatureSolution.push_back(aSolution.temperature);
        waterContentSolution.push_back(aSolution.waterContent);
        temperatures = aSolution.temperature;
        humidities = aSolution.humidity;
        ++timestepIndex;
    }

    std::vector<std::vector<double>> correctWaterContentSolution{{3.50054770511, 3.50054770511, 0.00339663192382, 0.00339663192382, 6.59158931246e-06, 6.59158931245e-06},
 {5.53079501349, 5.53079501352, 0.0104299424078, 0.0104299424078, 3.01784635506e-05, 3.01784635506e-05},
 {6.62164248998, 6.62164248976, 0.0191201831978, 0.0191201831976, 7.93100765378e-05, 7.93100765379e-05},
 {6.95584180453, 6.95584180452, 0.0286810707844, 0.0286810707842, 0.000160440179644, 0.000160440179644},
 {6.66561925971, 6.6656192597, 0.0384290743462, 0.0384290743459, 0.000277070963172, 0.000277070963173},
 {6.25116136778, 6.25116136781, 0.0480987183214, 0.0480987183212, 0.000430562764444, 0.000430562764445},
 {5.74773774461, 5.74773774436, 0.0574933245242, 0.0574933245241, 0.000620528018078, 0.000620528018079},
 {5.20004773133, 5.20004773109, 0.0663895342694, 0.0663895342695, 0.000844856659303, 0.000844856659304},
 {4.68128639736, 4.6812863973, 0.0743738657392, 0.0743738657402, 0.00109916809417, 0.00109916809417},
 {4.20013529463, 4.20013529465, 0.0814663635064, 0.0814663635075, 0.00137872186691, 0.00137872186691}};

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);
    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{3.98068689083, 3.98068689083, 2.06994366187, 2.06994366187, 1.54920917115, 1.54920917115},
 {5.57377411226, 5.57377411226, 3.82555600128, 3.82555600128, 3.25290072123, 3.25290072123},
 {6.54445068255, 6.54445068256, 5.16758624654, 5.16758624654, 4.6859229094, 4.6859229094},
 {7.2039313674, 7.2039313674, 6.16769454014, 6.16769454014, 5.79495269913, 5.79495269913},
 {7.64917700577, 7.64917700577, 6.89420294534, 6.89420294534, 6.61770839839, 6.61770839839},
 {7.94403695646, 7.94403695646, 7.40923535602, 7.40923535602, 7.21017270552, 7.21017270552},
 {8.10950716586, 8.10950716587, 7.75279016071, 7.75279016071, 7.61636402039, 7.61636402039},
 {8.15628882194, 8.15628882196, 7.95016107806, 7.95016107806, 7.86628560554, 7.86628560554},
 {8.11746243095, 8.11746243095, 8.03118970151, 8.03118970151, 7.98981837118, 7.98981837118},
 {7.98755966454, 7.98755966454, 8.00766509826, 8.00766509826, 8.00330249545, 8.00330249545}};

    TestHelper::dumpGolden("correctTemperatureSolution", temperatureSolution);
    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}
