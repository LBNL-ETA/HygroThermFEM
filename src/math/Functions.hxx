#pragma once

#include <concepts>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <vector>

#include "Interpolator.hxx"
#include "NodalArray.hxx"
#include "Point.hxx"

/// Functions interface is used to build function that are used for matrix
/// building. Functions are stacked together to make full function that later
/// will be stored in FEM element.

namespace HygroThermFEM
{
    enum class Variable;

    struct State;

    class INode2D;

    class INodes;

    class IMaterial;

    //! \brief Calculates vapor pressure at given temperature
    //!
    //! \param temperature Temperature in Celsius
    //! \return vapor pressure [Pa]
    double vaporPressureAtTemperature(double temperature);

    //! \brief Analytic temperature derivative of the saturation vapour pressure, dp_sat/dT.
    //!
    //! \param temperature Temperature in Celsius
    //! \return derivative of the saturation vapour pressure [Pa/K]
    double vaporPressureDerivativeAtTemperature(double temperature);

    //! \brief Vapour content carried by one pascal of vapour pressure, 1 / (R_v T), from
    //! the ideal gas law.
    //!
    //! \param temperature Temperature in Celsius
    //! \return vapour content per vapour pressure [kg/(m^3 Pa)]
    double vaporContentPerPressureAtTemperature(double temperature);

    //! \brief Saturation function
    //!
    //! \param temperature Temperature in Celsius
    //! \return water content [kg/m^3]
    double saturationConcentrationAtTemperature(double temperature);

    //! \brief Analytic temperature derivative of the saturation concentration, dc_sat/dT.
    //!
    //! \param temperature Temperature in Celsius
    //! \return derivative of water content with respect to temperature [kg/(m^3 K)]
    double saturationConcentrationDerivativeAtTemperature(double temperature);

    //! Heat of evaporation
    //!
    //! \param temperature Temperature in Celsius
    //! \return Heat of evaporation
    double heatOfEvaporation(double temperature);

    //! \brief Diffusion coefficient of water vapour in stagnant air (Hagentoft 2001):
    //! E(T) = (22.2 + 0.14 * T_C) * 1e-6. Equals 2.5e-5 at exactly 20 C.
    //!
    //! \param temperature Temperature in Celsius
    //! \return diffusion coefficient [m^2/s]
    double vaporDiffusionCoefficientAtTemperature(double temperature);

    //! \brief Vapour permeability of stagnant air, E(T) / (R_v T): the coefficient of the
    //! vapour PRESSURE gradient in the diffusion flux g_v = -(E / (mu R_v T)) grad(p).
    //!
    //! \param temperature Temperature in Celsius
    //! \return vapour permeability of air [kg/(m s Pa)]
    double vaporPermeabilityOfAirAtTemperature(double temperature);

    //! \brief Definition of interface used to perform various calculation(s) over state given in
    //! \brief node(s).
    //!
    //! When differential equation defines certain physical phenomenon contain functions that are
    //! dependent on some of state variables or they are simply constants, this class must be used
    //! as a parent.
    class IValue
    {
    public:
        //! \brief Value at given node (redefined at every child class).
        //!
        //! \param node Node for which value is calculated for.
        //! \return State variable value for given node
        virtual double value(const INode2D & node) const = 0;

        //! \brief Values at all nodes given with parameter INodes.
        //!
        //! \param nodes Array of nodes for which values are being requested
        //! \return Array of state variable values for requested nodes
        virtual NodalValues values(const INodes & nodes) const;

        //! \brief Missing default destructor in abstract class can cause memory leaks.
        virtual ~IValue() = default;
    };

    using iValue = std::unique_ptr<IValue>;

    //! \brief A type that can produce a scalar value for a node.
    //!
    //! Captures the contract the function-composition layer relies on (every IValue-derived
    //! function as well as IOperation itself satisfies it). Used to constrain the static
    //! composition templates so misuse produces a readable diagnostic instead of a wall of
    //! template errors; it does not change the runtime polymorphism of IValue.
    template<class T>
    concept Evaluable = requires(const T obj, const INode2D & node) {
        { obj.value(node) } -> std::convertible_to<double>;
    };

    //////////////////////////////////////////////////////////////////
    ///  IFunction
    //////////////////////////////////////////////////////////////////

    //! \brief Interface for all functions that will be dependent on one of state variables.
    //!
    //! Any function that is dependent on any of state variables must be inherited from this class.
    //! Passed Variable will be used to automatically read value of state variable and perform
    //! calculations.
    class IFunction : public IValue
    {
    public:
        //! \brief Basic constructor
        //!
        //! \param t_Property Variable for which function will be calculated.
        IFunction(Variable t_Property);

        //! \brief Returns function evaluation for given node.
        //!
        //! Reads only the current-timestep property: this runs once per tree leaf per node
        //! on every assembly, and almost no function consumes the previous value. The few
        //! secant-style functions that do (SorptionSecantCapacity, FusionSecantCapacity)
        //! override value() to read both timesteps.
        //!
        //! \param node
        //! \return Node at which function will be evaluated.
        virtual double value(const INode2D & node) const override;

    protected:
        //! \brief Interface for function definition. This is place where in inherited classes
        //! function \brief definitions will be stored.
        //!
        //! \param t_position Value at which function will be evaluated.
        //! \param t_previousTimestep Value from previous timestep.
        //! \return evaluated state variable value.
        virtual double evaluateFunction(double t_position = 0,
                                        double t_previousTimestep = 0) const = 0;

        /// Variable that is used to calculate function value. It is extracted from current
        /// domain (material) point.
        const Variable m_Property;

        //! Evaluates with both the current and previous timestep values of the property;
        //! for the secant-style functions that override value() with this.
        [[nodiscard]] double valueWithPreviousTimestep(const INode2D & node) const;
    };

    //////////////////////////////////////////////////////////////////
    ///  Constant
    //////////////////////////////////////////////////////////////////

    //! \brief Simple constant variable that will be used in function definitions for finite
    //! elements.
    class Constant : public IFunction
    {
    public:
        Constant(double value);

        //! Direct override: a constant needs no node property lookup at all.
        double value(const INode2D & node) const override;

    private:
        double evaluateFunction(double t_position, double t_previousTimestep) const override;

        double m_Value;
    };

    enum class Operation
    {
        MULT,
        DIV,
        ADD,
        SUB
    };

    //////////////////////////////////////////////////////////////////
    ///  IOperation
    //////////////////////////////////////////////////////////////////

    //! \brief It is used to support operation with functions.
    //!
    //! Functions that are child of IValue are used directly in differential equations.
    //! Those functions can be stacked with ordinary operations. This class is used to support
    //! those operations.
    template<Evaluable T, Evaluable U>
    class IOperation : public IValue
    {
    public:
        //! Constructor that accept two operands and operation.
        IOperation(const T t, const U s, const Operation & op) :
            m_Function1(std::move(t)),
            m_Function2(std::move(s)),
            m_Operation(op)
        {}

        //! Returns value of operation.
        double value(const INode2D & node) const override
        {
            const auto lhs = m_Function1.value(node);
            const auto rhs = m_Function2.value(node);

            switch(m_Operation)
            {
                case Operation::MULT:
                    return lhs * rhs;
                case Operation::DIV:
                    return lhs / rhs;
                case Operation::ADD:
                    return lhs + rhs;
                case Operation::SUB:
                    return lhs - rhs;
            }

            return 0.0;
        }

    private:
        /// Functions can be shared between different operations and that is why it is
        /// necessary to share function
        const T m_Function1;
        const U m_Function2;

        const Operation m_Operation;
    };

    //////////////////////////////////////////////////////////////////
    ///  Operators for IValue
    //////////////////////////////////////////////////////////////////

    ////	operator+

    //! template operator + for any class derived from IValue. It accepts two operands.
    template<typename T, typename U>
    typename std::enable_if<std::is_base_of<IValue, T>::value, IOperation<T, U>>::type
      operator+(const T & t, const U & u)
    {
        return IOperation<T, U>(t, u, Operation::ADD);
    }

    //! template operator + for any class derived from IValue. It accepts two operands one of which
    //! is type of double.
    template<typename T>
    typename std::enable_if<std::is_base_of<IValue, T>::value, IOperation<T, Constant>>::type
      operator+(const T & t, const double & u)
    {
        Constant con{u};
        return IOperation<T, Constant>(t, con, Operation::ADD);
    }

    //! template operator + for any class derived from IValue. It accepts two operands one of which
    //! is type of double.
    template<typename U>
    typename std::enable_if<std::is_base_of<IValue, U>::value, IOperation<Constant, U>>::type
      operator+(const double & t, const U & u)
    {
        Constant con{t};
        return IOperation<Constant, U>(con, u, Operation::ADD);
    }

    ////	operator-

    //! template operator - for any class derived from IValue. It accepts two operands.
    template<typename T, typename U>
    typename std::enable_if<std::is_base_of<IValue, T>::value, IOperation<T, U>>::type
      operator-(const T & t, const U & u)
    {
        return IOperation<T, U>(t, u, Operation::SUB);
    }

    //! template operator - for any class derived from IValue. It accepts two operands one of which
    //! is type of double.
    template<typename T>
    typename std::enable_if<std::is_base_of<IValue, T>::value, IOperation<T, Constant>>::type
      operator-(const T & t, const double & u)
    {
        Constant con{u};
        return IOperation<T, Constant>(t, con, Operation::SUB);
    }

    //! template operator - for any class derived from IValue. It accepts two operands one of which
    //! is type of double.
    template<typename U>
    typename std::enable_if<std::is_base_of<IValue, U>::value, IOperation<Constant, U>>::type
      operator-(const double & t, const U & u)
    {
        Constant con{t};
        return IOperation<Constant, U>(con, u, Operation::SUB);
    }

    ////	operator*

    //! template operator * for any class derived from IValue. It accepts two operands.
    template<typename T, typename U>
    typename std::enable_if<std::is_base_of<IValue, T>::value, IOperation<T, U>>::type
      operator*(const T & t, const U & u)
    {
        return IOperation<T, U>(t, u, Operation::MULT);
    }

    //! template operator * for any class derived from IValue. It accepts two operands one of which
    //! is type of double.
    template<typename T>
    typename std::enable_if<std::is_base_of<IValue, T>::value, IOperation<T, Constant>>::type
      operator*(const T & t, const double & u)
    {
        Constant con{u};
        return IOperation<T, Constant>(t, con, Operation::MULT);
    }

    //! template operator * for any class derived from IValue. It accepts two operands one of which
    //! is type of double.
    template<typename U>
    typename std::enable_if<std::is_base_of<IValue, U>::value, IOperation<Constant, U>>::type
      operator*(const double & t, const U & u)
    {
        Constant con{t};
        return IOperation<Constant, U>(con, u, Operation::MULT);
    }

    ////	operator/

    //! template operator / for any class derived from IValue. It accepts two operands.
    template<typename T, typename U>
    typename std::enable_if<std::is_base_of<IValue, T>::value, IOperation<T, U>>::type
      operator/(const T & t, const U & u)
    {
        return IOperation<T, U>(t, u, Operation::DIV);
    }

    //! template operator / for any class derived from IValue. It accepts two operands one of which
    //! is type of double.
    template<typename T>
    typename std::enable_if<std::is_base_of<IValue, T>::value, IOperation<T, Constant>>::type
      operator/(const T & t, const double & u)
    {
        Constant con{u};
        return IOperation<T, Constant>(t, con, Operation::DIV);
    }

    //! template operator / for any class derived from IValue. It accepts two operands one of which
    //! is type of double.
    template<typename U>
    typename std::enable_if<std::is_base_of<IValue, U>::value, IOperation<Constant, U>>::type
      operator/(const double & t, const U & u)
    {
        Constant con{t};
        return IOperation<Constant, U>(con, u, Operation::DIV);
    }

    //////////////////////////////////////////////////////////////////
    ///  State value
    //////////////////////////////////////////////////////////////////

    //! \brief Class that simply returns value of state variable.
    //!
    //! In some of differential equations, value of current state variable can depend on value of
    //! state variable previously calculated. For example, temperature distribution will be
    //! dependent on water content.
    class StateValue : public IFunction
    {
    public:
        //! \brief Constructor
        //!
        //! \param property Variable that StateValue represents.
        StateValue(Variable property);

    private:
        //! \brief Inherited function evaluation for current property
        //!
        //! \param t_position Position for which state value will be evaluated at. In this case it
        //! is simply state variable value itself.
        //! \param t_previousTimestep Value at previous timestep (Not used in this case).
        //! \return Value at given postion (Equal to position in this case.
        double evaluateFunction(double t_position, double t_previousTimestep) const override;
    };

    //////////////////////////////////////////////////////////////////
    ///  TabularFunction1D
    //////////////////////////////////////////////////////////////////

    //! \brief Interface for classic tabular curve.
    //!
    //! Tabular function is made to simply return adequate value from table. Search function is
    //! performed over first column and return value is calculated from second column.
    class TabularFunction1D : public IFunction
    {
    public:
        //! \brief Table construction from standard vector.
        //!
        //! \param values Vector of x,y pairs that will go into table.
        //! \param property State variable that represent value type in first column.
        //! \param interpolator Interpolation strategy used for in-between values.
        TabularFunction1D(const std::vector<FenestrationCommon::point> &values,
                          Variable property,
                          FenestrationCommon::Interpolator interpolator =
                          FenestrationCommon::Interpolation::Linear);

        //! \brief Table construction from initializer list.
        //!
        //! \param list Initializer list of x,y pairs that will go into table.
        //! \param property Variable FenestrationCommon::Interpolator n.
        //! \param interpolator Interpolation strategy used for in-between values.
        TabularFunction1D(const std::initializer_list<FenestrationCommon::point> & list,
                          Variable property,
                          FenestrationCommon::Interpolator interpolator =
                            FenestrationCommon::Interpolation::Linear);

        //! \brief The table read at a given abscissa, for callers that resolve the
        //! abscissa themselves (a material's own water content, for instance) rather than
        //! through a node's state.
        [[nodiscard]] double at(double position) const;

        //! \brief Returns maximum value for first column.
        double maxX() const;

        //! \brief Returns maximum value from second column.
        double maxY() const;

        //! \brief FenestrationCommon::Interpolator
        double minX() const;

        //! \brief Returns minimum value from second column.
        double minY() const;

        //! \brief Returns tabular values as standard vector of pairs.
        std::vector<FenestrationCommon::point> & getCurve();

        //! \brief Returns tabular values as standard vector of pairs (read-only).
        const std::vector<FenestrationCommon::point> & getCurve() const;

    protected:
        std::vector<FenestrationCommon::point> m_Curve;
        FenestrationCommon::Interpolator m_Interpolator;

        //! \brief Function to calculate value from given table.
        virtual double evaluateFunction(double t_position,
                                        double t_previousTimestep) const override;

        //! \brief Helper function that returns two closest points for interpolation.
        virtual std::pair<FenestrationCommon::point, FenestrationCommon::point>
          getInterpolationPoints(std::vector<FenestrationCommon::point>::const_iterator & it, const std::vector<FenestrationCommon::
                                 point> & table) const;

        //! \brief Expands table into two points if only one point is provided.
        void checkIfCurveIsSinglePoint();
    };

    //////////////////////////////////////////////////////////////////
    ///  TabularFunction2D
    //////////////////////////////////////////////////////////////////

    //! \brief Interface for tabular function in 2D space.
    //!
    //! Some properties are provided with two dimensional table. Good example is thermal
    //! conductivity that is both temperature and moisture dependent.
    class TabularFunction2D : public TabularFunction1D
    {
    public:
        //! \brief Constructor of 2D table
        //! 2D table will be constructed of two tables that will form two dimensional table.
        //!
        //! \param firstValues Values for first table dependency
        //! \param firstTableMeasuredAt At which value is first table measured at. If for example, first table is
        //! temperature dependent and second table is humidity dependent, then this value should represent.
        //! at which humidity first table values are measured at.
        //! \param firstProperty Property of first table.
        //! \param secondValues Values for second table dependency.
        //! \param secondTableMeasureAt Value at which second table is measure at.
        //! \param secondProperty Property of second table.
        //! \param interpolator Interpolation strategy.
        TabularFunction2D(const std::vector<FenestrationCommon::point> &firstValues,
                          double firstTableMeasuredAt,
                          Variable firstProperty,
                          const std::vector<FenestrationCommon::point> &secondValues,
                          double secondTableMeasureAt,
                          Variable secondProperty,
                          const FenestrationCommon::Interpolator & interpolator =
                          FenestrationCommon::Interpolation::Linear);

        double value(const INode2D & node) const override;

        //! \brief Resolves the first table's abscissa through a material instead of the
        //! node's averaged state.
        //!
        //! A moisture-dependent conductivity is keyed by water content, and at a material
        //! interface the node's averaged Variable::water is not this material's own w at
        //! the node's humidity -- the same reason LiquidTransportationCurve and
        //! VaporPermeability bind to a material. Bound tables read w through
        //! material.waterContent(node); unbound ones read the node property as before.
        void bindMaterial(const IMaterial & material);

        double maxXFirstTable() const;
        double maxYFirstTable() const;

        //! \brief The first table's points as given, for callers that inspect its axis.
        [[nodiscard]] const std::vector<FenestrationCommon::point> & firstTable() const;

    private:
        //! First-table abscissa at a node, through the bound material when there is one.
        [[nodiscard]] double firstTableValue(const INode2D & node) const;

        //! \brief Function to find y value from vector of points
        //!
        //! \param table Table of x-y points
        //! \param value x-value in table for which y-value needs to be evaluated.
        //! \return y-value for corresponding passed x-value
        double findValueAtPoint(const std::vector<FenestrationCommon::point> & table, double value) const;

        TabularFunction1D m_FirstTable;
        Variable m_FirstProperty;
        const IMaterial * m_Material{nullptr};

        // Both tables need to match resulting value at measured properties
        double m_CommonValueAtMeasuredTables;
    };

    //////////////////////////////////////////////////////////////////
    ///  TabularDerivative
    //////////////////////////////////////////////////////////////////

    //! \brief Estimates tabular derivative.
    //!
    //! This class is different from ordinary derivative because it extends over the
    //! limits. This is important in iterations when first derivative really needs
    //! to be evaluated outside of limits or convergence will produce incorrect
    //! results (sorption curve is good example).
    class TabularDerivative : public IFunction
    {
    public:
        //! \brief Construction of tabular derivative from standard vector values.
        //!
        //! \param values Points that construct the table.
        //! \param property Variable that represent value type in x coordinate.
        TabularDerivative(std::vector<FenestrationCommon::point> values, Variable property);

        //! \brief Construction of tabular derivative from initializer_list.
        //!
        //! \param list Initializer list used to construct tabular derivative.
        //! \param property Variable that represent value type in first column.
        TabularDerivative(const std::initializer_list<FenestrationCommon::point> & list,
                          Variable property);

    protected:
        std::vector<FenestrationCommon::point> m_Curve;

        //! \brief Evaluation function for given class (override from base class).
        //!
        //! \param t_position value for which function needs to be evaluated.
        //! \param t_previousTimestep Value in previous timestep.
        //! \return Value for given function at requested position.
        double evaluateFunction(double t_position, double t_previousTimestep) const override;

        //! \brief Helper function that returns two closest points for interpolation.
        virtual std::pair<FenestrationCommon::point, FenestrationCommon::point>
          getInterpolationPoints(std::vector<FenestrationCommon::point>::const_iterator & it,
                                 const std::vector<FenestrationCommon::point> & table) const;
    };

    //////////////////////////////////////////////////////////////////
    ///  TabularDerivativeSmooth
    //////////////////////////////////////////////////////////////////

    //! \brief Estimates tabular derivative with values being smoothed between different values.
    //!
    //! When providing table with x-y values, calculating simple derivative will cause step function
    //! between certain values. This class will provide smooth transition between different values.
    class TabularDerivativeSmooth : public IFunction
    {
    public:
        //! \brief Construction of tabular derivative from standard vector values.
        //!
        //! \param values Points that construct the table
        //! \param property Variable that represent value type in first column.
        TabularDerivativeSmooth(const std::vector<FenestrationCommon::point> & values,
                                Variable property);

        //! \brief Construction of tabular derivative from standard vector values.
        //!
        //! \param list Initializer list used to construct tabular derivative.
        //! \param property Variable that represent value type in first column.
        TabularDerivativeSmooth(const std::initializer_list<FenestrationCommon::point> & list,
                                Variable property);

    protected:
        std::vector<FenestrationCommon::point> m_Curve;

        //! Overriden evaluation function.
        double evaluateFunction(double t_position, double t_previousTimestep) const override;

        //! Helper function that returns two closest points for interpolation.
        virtual std::pair<FenestrationCommon::point, FenestrationCommon::point>
          getInterpolationPoints(std::vector<FenestrationCommon::point>::const_iterator & it, const std::vector<FenestrationCommon::
                                 point> & table) const;
    };

    //////////////////////////////////////////////////////////////////
    ///  SorptionSecantCapacity
    //////////////////////////////////////////////////////////////////

    //! \brief Mass-conservative moisture storage capacity xi = dw/dphi.
    //!
    //! Instead of the tangent slope dw/dphi evaluated at the current humidity, this
    //! returns the secant slope (w(phi) - w(phi_prev)) / (phi - phi_prev) between the
    //! previous-timestep humidity phi_prev and the current iterate phi. With a lumped
    //! capacity matrix this makes C * (phi - phi_prev) telescope to the change in stored
    //! moisture w(phi) - w(phi_prev), so the transient scheme conserves total moisture
    //! even where the sorption curve is steeply nonlinear (near saturation). This is the
    //! standard mass-conservative ("modified Picard", Celia et al. 1990) treatment of the
    //! storage term; the previous tangent form could create or destroy moisture over a
    //! step, producing the non-physical, settings-dependent results seen at high humidity.
    //!
    //! When phi has not changed from the previous timestep the secant is undefined and a
    //! finite-difference tangent is used instead. w(phi) is the material sorption curve,
    //! evaluated with the same linear interpolation as the rest of the engine.
    class SorptionSecantCapacity : public TabularFunction1D
    {
    public:
        SorptionSecantCapacity(const std::vector<FenestrationCommon::point> & sorptionCurve,
                               Variable property);

        //! Secant over the step: needs the previous-timestep value too.
        double value(const INode2D & node) const override;

    protected:
        double evaluateFunction(double t_position, double t_previousTimestep) const override;
    };

    //////////////////////////////////////////////////////////////////
    ///  LiquidTransportationCurve
    //////////////////////////////////////////////////////////////////

    //! \brief Liquid transport coefficient curve K_l(w).
    //!
    //! Liquid transport curves are tabulated against material water content `w`.
    //! At a material interface, a node carries an averaged water content
    //! (computed across all materials touching that node by `Node2D::calcWaterContent`),
    //! which does NOT correspond to any single material's `w(phi)` at the node's
    //! humidity. Looking up `K_l` at the averaged `w` therefore yields a coefficient
    //! that is wrong for the element doing the lookup. To prevent that, the curve
    //! is bound to a specific material at construction time and resolves `w` for
    //! the lookup by calling `material.waterContent(node)` — i.e., the material's
    //! own `w(node.humidity)` — instead of going through the node's averaged
    //! `Variable::water` property. The bound material is normally the owning
    //! element's material.
    class LiquidTransportationCurve : public TabularFunction1D
    {
    public:
        //! Construction from standard vector values, bound to a material.
        //!
        //! \param vec      Liquid-transport curve points (w, K_l).
        //! \param material Material whose water content is used to resolve the
        //!                 lookup key when this curve is evaluated at a node.
        LiquidTransportationCurve(const std::vector<FenestrationCommon::point> & vec,
                                  const IMaterial & material);

        //! Construction from initializer list, bound to a material.
        //!
        //! \param list     Liquid-transport curve points (w, K_l).
        //! \param material Material whose water content is used to resolve the
        //!                 lookup key when this curve is evaluated at a node.
        LiquidTransportationCurve(const std::initializer_list<FenestrationCommon::point> & list,
                                  const IMaterial & material);

        //! Override that resolves `w` through the bound material instead of via
        //! `node.property(Variable::water)`. See class comment for the reason.
        double value(const INode2D & node) const override;

    protected:
        //! Helper function that returns two closest points for interpolation.
        std::pair<FenestrationCommon::point, FenestrationCommon::point> getInterpolationPoints(
            std::vector<FenestrationCommon::point>::const_iterator & it,
            const std::vector<FenestrationCommon::point> & table) const override;

    private:
        const IMaterial & m_Material;
    };

    //////////////////////////////////////////////////////////////////
    ///  SaturationFunction
    //////////////////////////////////////////////////////////////////

    //! \brief Saturation vapour pressure p_sat(T) [Pa]: with the relative humidity it forms
    //! the potential of vapour diffusion, p = phi p_sat(T).
    class SaturationFunction : public IFunction
    {
    public:
        //! Construction of saturation function.
        SaturationFunction();

    private:
        //! Overriden evaluation function.
        double evaluateFunction(double t_position, double t_previousTimestep) const override;
    };

    //////////////////////////////////////////////////////////////////
    ///  SaturationDerivative
    //////////////////////////////////////////////////////////////////

    //! \brief Temperature derivative of the saturation vapour pressure, dp_sat/dT.
    //!
    //! Evaluated analytically via vaporPressureDerivativeAtTemperature. Any
    //! future change to the vapour-pressure expression (e.g. an over-ice branch) must be
    //! mirrored in that derivative.
    class SaturationDerivative : public IFunction
    {
    public:
        SaturationDerivative();

    private:
        //! Overriden evaluation function.
        double evaluateFunction(double t_position, double t_previousTimestep) const override;
    };

    //////////////////////////////////////////////////////////////////
    ///  VaporPermeability
    //////////////////////////////////////////////////////////////////

    //! \brief Water vapour permeability delta = E(T) / mu with the temperature-dependent
    //! diffusion coefficient E(T) per Hagentoft (see vaporDiffusionCoefficientAtTemperature)
    //! and the material's vapour diffusion resistance factor mu.
    //! \brief mu(w) lookup for a moisture-dependent vapour diffusion resistance factor.
    //!
    //! Exists so VaporPermeability can evaluate the curve at a water content resolved
    //! through the MATERIAL rather than at the node's averaged Variable::water. The
    //! distinction matters at a material interface, where the node's averaged water
    //! content is not consistent with this material's own curve -- the same reason
    //! LiquidTransportationCurve overrides value().
    class ResistanceFactorCurve : public TabularFunction1D
    {
    public:
        explicit ResistanceFactorCurve(const std::vector<FenestrationCommon::point> & curve);

        //! Resistance factor at a given water content [kg/m3].
        [[nodiscard]] double at(double waterContent) const;
    };

    //! \brief Water vapour permeability, delta_p = D_air(T) / (mu R_v T) [kg/(m s Pa)],
    //! the coefficient of the vapour pressure gradient.
    //!
    //! The resistance factor mu is EITHER a single value OR a curve in water content, and
    //! both live in this one class on purpose. The element assembly composes this function
    //! into static expression templates, so a material that varies mu must not change the
    //! concrete type the element builds -- which is what a separate class for the tabular
    //! form would force. Constructing with a curve is what EN 15026:2007 Annex A needs:
    //! its resistance factor runs from 212 to 866 over the benchmark's moisture range.
    class VaporPermeability : public IFunction
    {
    public:
        //! \param t_resistanceFactor Material vapour diffusion resistance factor mu [-].
        explicit VaporPermeability(double t_resistanceFactor);

        //! \param t_resistanceFactorCurve Resistance factor against water content, mu(w).
        //! \param t_material Material whose water content resolves the lookup key.
        VaporPermeability(const std::vector<FenestrationCommon::point> & t_resistanceFactorCurve,
                          const IMaterial & t_material);

        //! Evaluates delta_p at the node, taking mu from whichever form was supplied.
        [[nodiscard]] double value(const INode2D & node) const override;

    private:
        //! Constant-factor evaluation. The moisture-dependent form resolves its water
        //! content from a node and so is served by value() instead.
        double evaluateFunction(double t_position, double t_previousTimestep) const override;

        //! The resistance factor this material applies at the given node.
        [[nodiscard]] double resistanceFactorAt(const INode2D & node) const;

        double m_ResistanceFactor{0.0};
        std::optional<ResistanceFactorCurve> m_ResistanceFactorCurve{};
        const IMaterial * m_Material{nullptr};
    };

    //////////////////////////////////////////////////////////////////
    ///  Heat of evaporation
    //////////////////////////////////////////////////////////////////

    //! \brief Heat of evaporation class represents heat evaporation dependency on temperature.
    class HeatOfEvaporation : public IFunction
    {
    public:
        //! Heat evaporation construction.
        HeatOfEvaporation();

    protected:
        //! Overriden evaluation function.
        double evaluateFunction(double t_position, double t_previousTimestep) const override;
    };


    //////////////////////////////////////////////////////////////////
    ///  Phase change
    //////////////////////////////////////////////////////////////////

    //! \brief Handles phase change around freezing point
    class PhaseChange : public IFunction
    {
    public:
        PhaseChange();

        //! Depends on the step history: needs the previous-timestep value too.
        double value(const INode2D & node) const override;

    protected:
        double evaluateFunction(double t_position, double t_previousTimestep) const override;
    };

    //////////////////////////////////////////////////////////////////
    ///  FusionSecantCapacity
    //////////////////////////////////////////////////////////////////

    //! \brief Liquid fraction lambda(T): 0 at and below Constants::IcePoint, 1 at and
    //! above Constants::FreezingPoint, linear between.
    [[nodiscard]] double liquidFractionFromTemperature(double temperature);

    //! \brief Latent-heat-of-fusion capacity per kilogram of condensed water.
    //!
    //! The mass-conservative secant of the fusion enthalpy L_f * lambda(T) over the
    //! timestep, (L_f * (lambda(T) - lambda(T_prev))) / (T - T_prev), falling back to
    //! the tangent L_f * dlambda/dT where the increment vanishes -- the same
    //! construction as SorptionSecantCapacity for the moisture storage. Composed in
    //! the thermal element as FusionSecantCapacity() * (liquid + ice) [J/(m^3 K)].
    //! Validated by the suite's Stefan-front and freeze--thaw enthalpy-conservation
    //! tests.
    class FusionSecantCapacity : public IFunction
    {
    public:
        FusionSecantCapacity();

        //! Secant over the step: needs the previous-timestep value too.
        double value(const INode2D & node) const override;

    protected:
        double evaluateFunction(double t_position, double t_previousTimestep) const override;
    };

}   // namespace HygroThermFEM
