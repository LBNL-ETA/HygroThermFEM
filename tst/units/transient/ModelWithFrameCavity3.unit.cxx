#include <gtest/gtest.h>
#include <set>

#include "HygroThermFEM2D.hxx"
#include "TestMaterials.hxx"
#include "TestHelpers.hxx"

using HygroThermFEM::State;

TEST(TestModelWithFrameCavity3, TestSingleFrameCavity)
{
    SCOPED_TRACE("Begin Test: Model with single frame cavity.");

    // Create multi-domain before materials
    HygroThermFEM::MultiDomain multiDomain;

    std::vector<double> gridX{0, 0.01, 0.02, 0.03, 0.04};
    std::vector<double> gridY{0, 0.05, 0.1, 0.15, 0.2};

    constexpr auto initialTemperature{20.0};
    constexpr auto initialHumidity{0.0};
    constexpr auto initialPressure{101325.0};

    constexpr State state({
        .temperature = initialTemperature,
        .humidity = initialHumidity,
        .pressure = initialPressure
    });

    // Crating grid nodes
    for(auto yVal : gridY)
    {
        for(auto xVal : gridX)
        {
            multiDomain.nodes().createNode({.x = xVal, .y = yVal, .state = state});
        }
    }

    auto params = TestHelper::CottaerSandstone();
    params.name = "Material 1";
    params.liquidTransportCurve = {{0, 0}, {180, 2e-6}};
    params.sorptionCurve = {{0, 0}, {1, 180}};
    const auto & solidMaterial = multiDomain.materials().createSolidMaterial(params);

    Gases::CGas gas;
    gas.addGasItem(0.1, Gases::GasDef::Air);
    gas.addGasItem(0.3, Gases::GasDef::Argon);
    gas.addGasItem(0.3, Gases::GasDef::Krypton);
    gas.addGasItem(0.3, Gases::GasDef::Xenon);

    auto & frameCavity = multiDomain.materials().createGas(
      "Frame Cavity 1", HygroThermFEM::CavityStandard::ISO15099, gas);

    // Elements that will contain frame cavity
    std::set<size_t> frameCavityElement{6, 7, 10};

    // Create elements grid
    size_t elementNumber{0u};
    for(auto ix = 1u; ix < gridX.size(); ++ix)
    {
        for(auto iy = 1u; iy < gridY.size(); ++iy)
        {
            {
                ++elementNumber;
                const auto node1 = ix * gridX.size() + iy - gridX.size();
                const auto node2 = ix * gridX.size() + iy - gridX.size() + 1u;
                const auto node3 = ix * gridX.size() + (iy + 1u);
                const auto node4 = ix * gridX.size() + iy;
                std::string materialName;
                if(frameCavityElement.find(elementNumber) != frameCavityElement.end())
                {
                    materialName = frameCavity.name();
                }
                else
                {
                    materialName = solidMaterial.name();
                }
                multiDomain.createElement({.node1 = node1, .node2 = node2, .node3 = node3, .node4 = node4, .material = materialName});
            }
        }
    }

    // Create Boundary Conditions
    const auto tAir{0.0};
    const auto hc{30.0};
    const auto humidity{0.6};

    const HygroThermFEM::FixedBCHCCoefficients bcCoeff{tAir, hc, humidity};

    // Build boundary condition nodes on left edge
    std::vector<size_t> bcnodes;
    for(size_t i = 0u; i < gridY.size(); ++i)
    {
        bcnodes.push_back(i * gridX.size() + 1);
    }

    // Now build boundary condition on left edge of domain rectangle
    for(size_t i = 1u; i < bcnodes.size(); ++i)
    {
        multiDomain.createBC_FixedHc(bcnodes[i - 1u], bcnodes[i], bcCoeff);
    }

    // Now perform transient calculation in order to make frame cavity update over the simulation
    constexpr auto dTime = 36000;
    constexpr auto nSteps = 10;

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

    // clang-format off
    // Re-captured when the element started reading the cavity's conductivity live:
    // the moisture field feels the cavity's keff from then on.
    std::vector<std::vector<double>> correctWaterContentSolution{{26.52079898, 1.369700764, 0.0669734533965, 0.00523783080559, 0.00462924025567, 26.5219667076, 1.16302291413, 0.180196197753, 0.0947443668141, 0.0121178219838, 26.5242355595, 0.971755436137, 0.258161001535, 0.145248335045, 0.0158722973173, 26.5219501216, 1.16091617912, 0.25764779032, 0.0191008189859, 0.00477312390295, 26.5207960706, 1.36943287542, 0.0655846319842, 0.00812035695912, 0.00111352521177},
 {70.1324623189, 2.72685167751, 0.115637541886, 0.00865857063552, 0.00742524230386, 70.7354931116, 2.36452441098, 0.32142165217, 0.158301601715, 0.0194808745982, 71.7165210404, 2.02463181672, 0.468071057158, 0.243445511357, 0.0256455910501, 70.3907111065, 2.35868937658, 0.452216279078, 0.0316003596992, 0.00770334175943, 69.852814903, 2.7249111776, 0.113752748966, 0.013269447927, 0.00177817599391},
 {90.6727344266, 4.80199886104, 0.185444105836, 0.0134061115032, 0.0109021784841, 91.0281420251, 4.22455172935, 0.539801113301, 0.246803459784, 0.0285686548228, 91.7190789842, 3.67123449435, 0.812857521866, 0.37999669255, 0.0375985147097, 90.7933712234, 4.19778134233, 0.744310253543, 0.0484463175208, 0.011278430312, 90.4909476511, 4.78060543412, 0.182698934627, 0.0199928739543, 0.00258295513164},
 {99.2202588282, 8.24919904483, 0.29785254621, 0.0209025778163, 0.0160210455806, 99.3991963039, 7.2961290846, 0.898671195906, 0.388266594858, 0.0419007396536, 99.8243304172, 6.36090495062, 1.38606105099, 0.598703969611, 0.0550979553276, 99.2761104001, 7.23987064896, 1.22109247158, 0.0747879091822, 0.0164945618852, 99.1317829978, 8.2011491514, 0.293772947103, 0.0302364865951, 0.00373478499776},
 {102.576359811, 12.6104563564, 0.463778699742, 0.03233321336, 0.023823348031, 102.68993791, 11.0732489036, 1.40902512529, 0.604922588039, 0.0621893090339, 102.991679866, 9.54683351983, 2.18129023245, 0.933809169205, 0.0817203294113, 102.625773365, 10.99380977, 1.91224867552, 0.115040873314, 0.0244115928496, 102.53309656, 12.5448467259, 0.457756909917, 0.0458484528782, 0.00545871412303},
 {103.898137579, 17.2487973216, 0.684565840499, 0.0484584144401, 0.0354473268154, 104.002962609, 14.9461682647, 2.04343777222, 0.909522735898, 0.0924116956934, 104.273754816, 12.6682444975, 3.12456868487, 1.40435967788, 0.121382070237, 103.963232118, 14.8491065191, 2.79981498832, 0.172386707774, 0.036199390028, 103.871640081, 17.1731358352, 0.675521323882, 0.0684577068915, 0.00801669892303},
 {104.459525721, 21.8313684199, 0.957057806671, 0.0696196173671, 0.052019154843, 104.574680601, 18.6264904239, 2.76645261187, 1.30545809746, 0.135538072335, 104.855950268, 15.5012766667, 4.13652613273, 2.01448879587, 0.177984896421, 104.542788841, 18.5145280607, 3.84900408475, 0.248663800706, 0.053038006298, 104.437687435, 21.7488857959, 0.943176987747, 0.0993667884948, 0.0116935296056},
 {104.740263081, 26.2320420775, 1.27667591988, 0.0958630379703, 0.0745657255516, 104.868226595, 22.0264061171, 3.54815421466, 1.78933464833, 0.194306715469, 105.172840588, 18.00810842, 5.15738935698, 2.75755490357, 0.255117927723, 104.837293822, 21.9018268703, 5.02455337764, 0.344634302033, 0.0760318173793, 104.718879569, 26.1439694591, 1.25532523024, 0.139552942342, 0.0167819615328},
 {104.916453393, 30.4134371897, 1.63870379269, 0.127070179974, 0.10396702543, 105.053984073, 25.1381944451, 4.36669642151, 2.35376365867, 0.271097555928, 105.382072119, 20.2147667671, 6.14912676532, 3.62061589613, 0.35588938691, 105.021599038, 25.0043033366, 6.29603476571, 0.460328228795, 0.106159645815, 104.894481832, 30.3204891983, 1.60647262, 0.18971602567, 0.0235720765139},
 {105.052213746, 34.371070662, 2.03872463984, 0.163053384892, 0.140938980681, 105.19475768, 27.9801596844, 5.20700235177, 2.98947421951, 0.367882635138, 105.541842121, 22.1613199456, 7.09045603061, 4.5878204585, 0.482860418447, 105.160392215, 27.84164737, 7.63855762621, 0.595325908779, 0.144253658709, 105.029691781, 34.2739731942, 1.99153892966, 0.250332964019, 0.0323446080704}};
    // clang-format on

    // Inspecting only first ten nodes

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);

    for(auto i = 0u; i < correctWaterContentSolution.size(); ++i)
    {
        for(auto j = 0u; j < correctWaterContentSolution[i].size(); ++j)
        {
            EXPECT_NEAR(correctWaterContentSolution[i][j], waterContentSolution[i][j], 1e-6);
        }
    }
}
