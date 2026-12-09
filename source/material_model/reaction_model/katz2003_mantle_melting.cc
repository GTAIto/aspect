// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2024-2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the source code and
// contributions can be found in the folder LICENSES and in
// LICENSE and CONTRIBUTING.md at the top level directory.
//
// ------------------------------------------------------

#include <algorithm>
#include <aspect/material_model/reaction_model/katz2003_mantle_melting.h>
#include <aspect/utilities.h>
#include <aspect/gravity_model/interface.h>
#include <aspect/adiabatic_conditions/interface.h>
#include <deal.II/base/parameter_handler.h>

namespace aspect
{
  namespace MaterialModel
  {
    namespace ReactionModel
    {
      template <int dim>
      double
      Katz2003MantleMelting<dim>::
          reference_darcy_coefficient() const
      {
        // 0.01 = 1% melt
        return reference_permeability * Utilities::fixed_power<3>(0.01) / viscosity_fluid;
      }

      template <int dim>
      double
      Katz2003MantleMelting<dim>::
          melt_fraction(const double temperature,
                        const double pressure) const
      {
        // anhydrous melting of peridotite after Katz, 2003
        const double T_solidus = A1 + 273.15 + A2 * pressure + A3 * pressure * pressure;
        const double T_lherz_liquidus = B1 + 273.15 + B2 * pressure + B3 * pressure * pressure;
        const double T_liquidus = C1 + 273.15 + C2 * pressure + C3 * pressure * pressure;

        // melt fraction for peridotite with clinopyroxene
        double peridotite_melt_fraction;
        if (temperature < T_solidus || pressure > 1.3e10)
          peridotite_melt_fraction = 0.0;
        else if (temperature > T_lherz_liquidus)
          peridotite_melt_fraction = 1.0;
        else
          peridotite_melt_fraction = std::pow((temperature - T_solidus) / (T_lherz_liquidus - T_solidus), beta);

        // melt fraction after melting of all clinopyroxene
        const double R_cpx = r1 + r2 * std::max(0.0, pressure);
        const double F_max = M_cpx / R_cpx;

        if (peridotite_melt_fraction > F_max && temperature < T_liquidus)
        {
          const double T_max = std::pow(F_max, 1 / beta) * (T_lherz_liquidus - T_solidus) + T_solidus;
          peridotite_melt_fraction = F_max + (1 - F_max) * std::pow((temperature - T_max) / (T_liquidus - T_max), beta);
        }
        return peridotite_melt_fraction;
      }

      template <int dim>
      double
      Katz2003MantleMelting<dim>::
          entropy_change(const double temperature,
                         const double pressure,
                         const double maximum_melt_fraction,
                         const NonlinearDependence::Dependence dependence) const
      {
        double entropy_gradient = 0.0;

        // calculate latent heat of melting
        // we need the change of melt fraction in dependence of pressure and temperature

        // for peridotite after Katz, 2003
        const double T_solidus = A1 + 273.15 + A2 * pressure + A3 * pressure * pressure;
        const double T_lherz_liquidus = B1 + 273.15 + B2 * pressure + B3 * pressure * pressure;
        const double T_liquidus = C1 + 273.15 + C2 * pressure + C3 * pressure * pressure;

        const double dT_solidus_dp = A2 + 2 * A3 * pressure;
        const double dT_lherz_liquidus_dp = B2 + 2 * B3 * pressure;
        const double dT_liquidus_dp = C2 + 2 * C3 * pressure;

        if (temperature > T_solidus && temperature < T_liquidus && pressure < 1.3e10)
        {
          // melt fraction when clinopyroxene is still present
          double melt_fraction_derivative_temperature = beta * std::pow((temperature - T_solidus) / (T_lherz_liquidus - T_solidus), beta - 1) / (T_lherz_liquidus - T_solidus);

          double melt_fraction_derivative_pressure = beta * std::pow((temperature - T_solidus) / (T_lherz_liquidus - T_solidus), beta - 1) * (dT_solidus_dp * (temperature - T_lherz_liquidus) + dT_lherz_liquidus_dp * (T_solidus - temperature)) / Utilities::fixed_power<2>(T_lherz_liquidus - T_solidus);

          // melt fraction after melting of all clinopyroxene
          const double R_cpx = r1 + r2 * std::max(0.0, pressure);
          const double F_max = M_cpx / R_cpx;

          if (melt_fraction(temperature, pressure) > F_max)
          {
            const double T_max = std::pow(F_max, 1.0 / beta) * (T_lherz_liquidus - T_solidus) + T_solidus;
            const double dF_max_dp = -M_cpx * Utilities::fixed_power<-2>(r1 + r2 * pressure) * r2;
            const double dT_max_dp = dT_solidus_dp + 1.0 / beta * std::pow(F_max, 1.0 / beta - 1.0) * dF_max_dp * (T_lherz_liquidus - T_solidus) + std::pow(F_max, 1.0 / beta) * (dT_lherz_liquidus_dp - dT_solidus_dp);

            melt_fraction_derivative_temperature = (1.0 - F_max) * beta * std::pow((temperature - T_max) / (T_liquidus - T_max), beta - 1) / (T_liquidus - T_max);

            melt_fraction_derivative_pressure = dF_max_dp - dF_max_dp * std::pow((temperature - T_max) / (T_liquidus - T_max), beta) + (1.0 - F_max) * beta * std::pow((temperature - T_max) / (T_liquidus - T_max), beta - 1) * (dT_max_dp * (T_max - T_liquidus) - (dT_liquidus_dp - dT_max_dp) * (temperature - T_max)) / Utilities::fixed_power<2>(T_liquidus - T_max);
          }

          double melt_fraction_derivative = 0;
          if (dependence == NonlinearDependence::temperature)
            melt_fraction_derivative = melt_fraction_derivative_temperature;
          else if (dependence == NonlinearDependence::pressure)
            melt_fraction_derivative = melt_fraction_derivative_pressure;
          else
            AssertThrow(false, ExcMessage("not implemented"));

          if (melt_fraction(temperature, pressure) >= maximum_melt_fraction)
            entropy_gradient = melt_fraction_derivative * peridotite_melting_entropy_change;
        }
        return entropy_gradient;
      }

      template <int dim>
      void
      Katz2003MantleMelting<dim>::
          calculate_reaction_rate_outputs(const typename Interface<dim>::MaterialModelInputs &in,
                                          typename Interface<dim>::MaterialModelOutputs &out) const

      {
        const std::shared_ptr<ReactionRateOutputs<dim>>
            reaction_rate_out = out.template get_additional_output_object<ReactionRateOutputs<dim>>();
            
        for (unsigned int i = 0; i < in.n_evaluation_points(); ++i)
        {
          const double maximum_melt_fraction = this->include_melt_transport()
                                                   ? in.composition[i][this->introspection().compositional_index_for_name("peridotite")]
                                                   : 0.0;

          if (this->include_melt_transport() && in.requests_property(MaterialProperties::reaction_rates))
          {
            const unsigned int porosity_idx = this->introspection().compositional_index_for_name("porosity");
            const unsigned int peridotite_idx = this->introspection().compositional_index_for_name("peridotite");
            const double old_porosity = in.composition[i][porosity_idx];
            const double solid_density = out.densities[i];
            const double mass_of_melt = old_porosity*reference_rho_fluid;
            double porosity_change = 0.0;
            double depletion_change = 0.0;

            if (fractional_melting)
            {
              // solidus is lowered by previous melting events (fractional melting)
              const double solidus_change = (maximum_melt_fraction - mass_of_melt/solid_density) * depletion_solidus_change;
              const double eq_melt_fraction = melt_fraction(in.temperature[i] - solidus_change, this->get_adiabatic_conditions().pressure(in.position[i]));
              porosity_change = eq_melt_fraction - mass_of_melt/solid_density;
              depletion_change = std::max(porosity_change, (eq_melt_fraction-maximum_melt_fraction));
            }
            else
            {
              // incremental batch melting
              // The mass of solid transferred to melt is (equilibrium_depletion-current_depletion)*(solid density). But the output of is 
              // this routine is mass fraction, thus there is no mulitiplication by solid density. It is positive for melting and 
              // negative for freezing. The freezing amount, however, is limited by the mass of melt present, old_porosity*(fluid density);
              // therefore the mass fraction transferred is >= -old_porosity*(fluid density)/(solid density).
              // Variable definitions:
              // "porosity_change"= the mass fraction of solid transfered to melt for the RHS of the porosity evolution equation.
              // "maximum_melt_fraction" = the depletion of the cell from the previous timestep
              // "eq_melt_fraction" = equilibrium depletion based on the cell's current temperature and pressure
              // "old_porosity" = porosity (i.e., volume fraction melt) of the cell from the previous timestep
              // "depletion_change" = same as porosity_change, but limited to be not more negative than (eq_melt_fraction - maximum_melt_fraction) 
              //                      to keepperidotite >=0 

              const double eq_melt_fraction = melt_fraction(in.temperature[i], this->get_adiabatic_conditions().pressure(in.position[i]));
              


              //We assume that if the equilibrium depletion = 0, then if there is melt, it should freeze. 
              if (eq_melt_fraction<= 0)
                //freeze the melt present, but if old_porosity<0 there will be melting and this
                //can diminish oscillations in peridotite due to advection below the solidus.
                porosity_change = -mass_of_melt/solid_density;
                
                //freeze only if porosity >0
                //porosity_change =-std::max(mass_of_melt,0.0)/solid_density;

            // remove melt that gets near the extraction_depth
              else if (this->get_geometry_model().depth(in.position[i]) < extraction_depth)
                porosity_change =-mass_of_melt/solid_density * \
                                 (in.position[i](1) - (this->get_geometry_model().maximal_depth() - extraction_depth)) / extraction_depth;           
              else
                porosity_change =  (eq_melt_fraction - maximum_melt_fraction);   

              if (mass_of_melt >= 0)
              {
                // if (eq_melt_fraction - maximum_melt_fraction) >0, then there's melting and both porosity & peridotite increase. 
                // if (eq_melt_fraction - maximum_melt_fraction) <0 then freezing, and change both porosity & peridotite by that difference
                // if eq_melt_fraction =0, porosity change is limited to freezing the amount of melt present, but depletion is limited to >=0
                porosity_change = std::max(porosity_change, -mass_of_melt/solid_density);
                depletion_change = std::max(porosity_change, eq_melt_fraction - maximum_melt_fraction); 
              }
              else
             {
               depletion_change = std::min(std::max(porosity_change, eq_melt_fraction - maximum_melt_fraction), 0.0);
             }


              /* If there is freezing, then it can't exceed the amount of melt present, and there will
              //be melting if oscillations due to advection lead to old_porosity<0.
              porosity_change = std::max(porosity_change,-mass_of_melt/solid_density);  

              //porosity_change = std::max(porosity_change,-std::max(mass_of_melt,0.0)/solid_density);

              //For melting porosity_change=(eq_melt_fraction - maximum_melt_fraction),
              //for freezing porosity_change = -mass_of_melt/solid_density.
              depletion_change =  std::max(porosity_change,(eq_melt_fraction - maximum_melt_fraction)); 

              //But if mass_of_melt <0 (due to errors, e.g., from advection), dont let depletion_change be positive, which would lead to negative peridotite.
              if (mass_of_melt < 0)
                depletion_change = std::min(depletion_change, 0.0);
                */

              // optional magma extraction channel
              const bool in_magma_extraction_channel = (magma_extraction_channel_indicator_function.value(in.position[i]) > 0.5) && in.temperature[i] <= channel_base_temperature;

              // For freezing, we have to multiply with the melting time scale to obtain the mass fraction change
              // that happens in the time defined by the melting time scale (as opposed to a rate).
              // This is later divided by the melting time scale to obtain the rate of melting or freezing, 
              // which is used in the operator splitting scheme.

              if (in_magma_extraction_channel && porosity_change < 0)
              {
                porosity_change = 0.0;
                depletion_change = 0.0;
              }
              else if (porosity_change < 0)
              {
                porosity_change *= freezing_rate * melting_time_scale;
                depletion_change *= freezing_rate * melting_time_scale;
              }
            }

            // because depletion is a volume-based, and not a mass-based property that is advected,
            // additional scaling factors on the right hand side apply
            for (unsigned int c = 0; c < in.composition[i].size(); ++c)
            {
              // fill reaction rate outputs, scaled by melting rate
              if (reaction_rate_out != nullptr && in.requests_property(MaterialProperties::reaction_rates))
              {
                if (c == peridotite_idx && this->get_timestep_number() > 0)
                  reaction_rate_out->reaction_rates[i][c] = depletion_change / melting_time_scale;
                else if (c == porosity_idx && this->get_timestep_number() > 0)
                  reaction_rate_out->reaction_rates[i][c] = porosity_change / melting_time_scale;
                else
                  reaction_rate_out->reaction_rates[i][c] = 0.0;
              }
            }
          }
          else
          {
            // no melting/freezing is used in the model --> set all reactions to zero
            for (unsigned int c = 0; c < in.composition[i].size(); ++c)
              if (reaction_rate_out != nullptr)
                reaction_rate_out->reaction_rates[i][c] = 0.0;
          }

          if (in.requests_property(MaterialProperties::entropy_derivative_pressure))
            out.entropy_derivative_pressure[i] = entropy_change(in.temperature[i], this->get_adiabatic_conditions().pressure(in.position[i]), maximum_melt_fraction, NonlinearDependence::pressure);
          if (in.requests_property(MaterialProperties::entropy_derivative_temperature))
            out.entropy_derivative_temperature[i] = entropy_change(in.temperature[i], this->get_adiabatic_conditions().pressure(in.position[i]), maximum_melt_fraction, NonlinearDependence::temperature);
        }
      }

      template <int dim>
      void
      Katz2003MantleMelting<dim>::
          calculate_fluid_outputs(const typename Interface<dim>::MaterialModelInputs &in,
                                  typename Interface<dim>::MaterialModelOutputs &out,
                                  const double reference_T) const
      {
        const std::shared_ptr<MeltOutputs<dim>> melt_out = out.template get_additional_output_object<MeltOutputs<dim>>();
        const unsigned int porosity_idx = this->introspection().compositional_index_for_name("porosity");

        if (melt_out != nullptr && in.requests_property(MaterialProperties::additional_outputs))
        {

          for (unsigned int i = 0; i < in.n_evaluation_points(); ++i)
          {
            double porosity = std::max(in.composition[i][porosity_idx], 0.0);
            // if in the magma extraction channel, permeability is constant, bulk viscosity has an upper limit based input temperature, and shear viscosity can be set
            const bool in_magma_extraction_channel = (magma_extraction_channel_indicator_function.value(in.position[i]) > 0.5) && in.temperature[i] <= channel_base_temperature;

            melt_out->fluid_viscosities[i] = viscosity_fluid;
            const double perm_porosity = (in_magma_extraction_channel && channel_porosity_for_permeability > 0)
                                             ? channel_porosity_for_permeability
                                             : porosity;
            melt_out->permeabilities[i] = reference_permeability * std::pow(perm_porosity, permeability_porosity_exponent_n) * std::pow(1.0 - perm_porosity, permeability_porosity_exponent_m);
            // first, calculate temperature dependence of density
            double temperature_dependence = 1.0;
            if (this->include_adiabatic_heating())
            {
              // temperature dependence is 1 - alpha * (T - T(adiabatic))
              temperature_dependence -= (in.temperature[i] - this->get_adiabatic_conditions().temperature(in.position[i])) * out.thermal_expansion_coefficients[i];
            }
            else
              temperature_dependence -= (in.temperature[i] - reference_T) * out.thermal_expansion_coefficients[i];

            // the fluid compressibility includes two parts, a constant compressibility, and a pressure-dependent one
            // this is a simplified formulation, experimental data are often fit to the Birch-Murnaghan equation of state
            const double fluid_compressibility = melt_compressibility / (1.0 + in.pressure[i] * melt_bulk_modulus_derivative * melt_compressibility);

            melt_out->fluid_densities[i] = reference_rho_fluid * std::exp(fluid_compressibility * (in.pressure[i] - this->get_surface_pressure())) * temperature_dependence;

            melt_out->fluid_density_gradients[i] = melt_out->fluid_densities[i] * melt_out->fluid_densities[i] * fluid_compressibility * this->get_gravity_model().gravity_vector(in.position[i]);

            const double phi_0 = 0.05;
            porosity = std::max(std::min(porosity, 0.995), 1e-4);

            // In channel with specified porosity: constant compaction viscosity, no temperature dependence.
            const double comp_visc_porosity = (in_magma_extraction_channel && channel_porosity_for_compaction_viscosity > 0)
                                                  ? channel_porosity_for_compaction_viscosity
                                                  : porosity;

            melt_out->compaction_viscosities[i] = xi_0 * phi_0 / comp_visc_porosity;

                double visc_temperature_dependence = 1.0;
                if (this->include_adiabatic_heating ())
                  {
                    const double delta_temp = in.temperature[i]-this->get_adiabatic_conditions().temperature(in.position[i]);
                    visc_temperature_dependence = std::clamp(std::exp(-thermal_bulk_viscosity_exponent*delta_temp/this->get_adiabatic_conditions().temperature(in.position[i])), 1e-4, 1e4);
                  }
                else
                  {
                    const double delta_temp = in.temperature[i]-reference_T;
                    const double T_dependence = (thermal_bulk_viscosity_exponent == 0.0
                                                 ?
                                                 0.0
                                                 :
                                                 thermal_bulk_viscosity_exponent*delta_temp/reference_T);
                    visc_temperature_dependence = std::clamp(std::exp(-T_dependence), 1e-4, 1e4);
                  }
                melt_out->compaction_viscosities[i] *= visc_temperature_dependence;
              }
          }

        if (this->include_melt_transport() && in.requests_property(MaterialProperties::viscosity))
        {
          for (unsigned int i = 0; i < in.n_evaluation_points(); ++i)
          {
            const double porosity = std::min(1.0, std::max(in.composition[i][porosity_idx], 0.0));
            out.viscosities[i] *= std::exp(-alpha_phi * porosity);
          }
          // Override shear viscosity in magma extraction channel if requested
          if (channel_shear_viscosity > 0)
          {
            for (unsigned int i = 0; i < in.n_evaluation_points(); ++i)
              if (magma_extraction_channel_indicator_function.value(in.position[i]) > 0.5 && in.temperature[i] <= channel_base_temperature)
                out.viscosities[i] = channel_shear_viscosity;
          }
        }
      }

      template <int dim>
      void
      Katz2003MantleMelting<dim>::declare_parameters(ParameterHandler &prm)
      {
        prm.declare_entry("A1", "1085.7",
                          Patterns::Double(),
                          "Constant parameter in the quadratic "
                          "function that approximates the solidus "
                          "of peridotite. "
                          "Units: $^{\\circ}C$.");
        prm.declare_entry("A2", "1.329e-7",
                          Patterns::Double(),
                          "Prefactor of the linear pressure term "
                          "in the quadratic function that approximates "
                          "the solidus of peridotite. "
                          "Units: $\\frac{^{\\circ}C}{\\text{Pa}}$.");
        prm.declare_entry("A3", "-5.1e-18",
                          Patterns::Double(),
                          "Prefactor of the quadratic pressure term "
                          "in the quadratic function that approximates "
                          "the solidus of peridotite. "
                          "Units: $\\frac{^{\\circ}C}{\\text{Pa}^2}$.");
        prm.declare_entry("B1", "1475.0",
                          Patterns::Double(),
                          "Constant parameter in the quadratic "
                          "function that approximates the lherzolite "
                          "liquidus used for calculating the fraction "
                          "of peridotite-derived melt. "
                          "Units: $^{\\circ}C$.");
        prm.declare_entry("B2", "8.0e-8",
                          Patterns::Double(),
                          "Prefactor of the linear pressure term "
                          "in the quadratic function that approximates "
                          "the  lherzolite liquidus used for "
                          "calculating the fraction of peridotite-"
                          "derived melt. "
                          "Units: $\\frac{^{\\circ}C}{\\text{Pa}}$.");
        prm.declare_entry("B3", "-3.2e-18",
                          Patterns::Double(),
                          "Prefactor of the quadratic pressure term "
                          "in the quadratic function that approximates "
                          "the  lherzolite liquidus used for "
                          "calculating the fraction of peridotite-"
                          "derived melt. "
                          "Units: $\\frac{^{\\circ}C}{\\text{Pa}^2}$.");
        prm.declare_entry("C1", "1780.0",
                          Patterns::Double(),
                          "Constant parameter in the quadratic "
                          "function that approximates the liquidus "
                          "of peridotite. "
                          "Units: $^{\\circ}C$.");
        prm.declare_entry("C2", "4.50e-8",
                          Patterns::Double(),
                          "Prefactor of the linear pressure term "
                          "in the quadratic function that approximates "
                          "the liquidus of peridotite. "
                          "Units: $\\frac{^{\\circ}C}{\\text{Pa}}$.");
        prm.declare_entry("C3", "-2.0e-18",
                          Patterns::Double(),
                          "Prefactor of the quadratic pressure term "
                          "in the quadratic function that approximates "
                          "the liquidus of peridotite. "
                          "Units: $\\frac{^{\\circ}C}{\\text{Pa}^2}$.");
        prm.declare_entry("r1", "0.5",
                          Patterns::Double(),
                          "Constant in the linear function that "
                          "approximates the clinopyroxene reaction "
                          "coefficient. "
                          "Units: non-dimensional.");
        prm.declare_entry("r2", "8e-11",
                          Patterns::Double(),
                          "Prefactor of the linear pressure term "
                          "in the linear function that approximates "
                          "the clinopyroxene reaction coefficient. "
                          "Units: $\\frac{1}{\\text{Pa}}$.");
        prm.declare_entry("beta", "1.5",
                          Patterns::Double(),
                          "Exponent of the melting temperature in "
                          "the melt fraction calculation. "
                          "Units: non-dimensional.");
        prm.declare_entry("Mass fraction cpx", "0.15",
                          Patterns::Double(),
                          "Mass fraction of clinopyroxene in the "
                          "peridotite to be molten. "
                          "Units: non-dimensional.");
        prm.declare_entry("Peridotite melting entropy change", "-300.",
                          Patterns::Double(),
                          "The entropy change for the phase transition "
                          "from solid to melt of peridotite. "
                          "Units: $\\frac{\\text{J}}{\\text{K}\\text{kg}}$.");
        prm.declare_entry("Reference melt density", "2500.",
                          Patterns::Double(0.),
                          "Reference density of the melt/fluid$\\rho_{f,0}$. "
                          "Units: $\\frac{\\text{kg}}{\\text{m}^3}$.");
        prm.declare_entry("Reference bulk viscosity", "1e22",
                          Patterns::Double(0.),
                          "The value of the constant bulk viscosity $\\xi_0$ of the solid matrix. "
                          "This viscosity may be modified by both temperature and porosity "
                          "dependencies. Units: $\\text{Pa}\\text{s}$.");
        prm.declare_entry("Reference melt viscosity", "10.",
                          Patterns::Double(0.),
                          "The value of the constant melt viscosity $\\eta_f$. Units: $\\text{Pa}\\text{s}$.");
        prm.declare_entry("Exponential melt weakening factor", "27.",
                          Patterns::Double(0.),
                          "The porosity dependence of the viscosity. Units: dimensionless.");
        prm.declare_entry("Thermal bulk viscosity exponent", "0.0",
                          Patterns::Double(0.),
                          "The temperature dependence of the bulk viscosity. Dimensionless exponent. "
                          "See the general documentation "
                          "of this model for a formula that states the dependence of the "
                          "viscosity on this factor, which is called $\\beta$ there.");
        prm.declare_entry("Melt extraction depth", "1000.0",
                          Patterns::Double(0.),
                          "Depth above that melt will be extracted from the model, "
                          "which is done by a negative reaction term proportional to the "
                          "porosity field. "
                          "Units: \\si{\\meter}.");
        prm.declare_entry("Melt compressibility", "0.0",
                          Patterns::Double(0.),
                          "The value of the compressibility of the melt. "
                          "Units: $\\frac{1}{\\text{Pa}}$.");
        prm.declare_entry("Melt bulk modulus derivative", "0.0",
                          Patterns::Double(0.),
                          "The value of the pressure derivative of the melt bulk "
                          "modulus. "
                          "Units: None.");
        prm.declare_entry("Use fractional melting", "false",
                          Patterns::Bool(),
                          "If fractional melting should be used (if true), including a solidus "
                          "change based on depletion (in this case, the amount of melt that has "
                          "migrated away from its origin), and freezing of melt when it has moved "
                          "to a region with temperatures lower than the solidus; or if batch "
                          "melting should be used (if false), assuming that the melt fraction only "
                          "depends on temperature and pressure, and how much melt has already been "
                          "generated at a given point, but not considering movement of melt in "
                          "the melting parameterization."
                          "\n\n"
                          "Note that melt does not freeze unless the 'Freezing rate' parameter is set "
                          "to a value larger than 0.");
        prm.declare_entry("Freezing rate", "0.0",
                          Patterns::Double(0.),
                          "Freezing rate of melt when in subsolidus regions. "
                          "If this parameter is set to a number larger than 0.0, it specifies the "
                          "fraction of melt that will freeze per year (or per second, depending on the "
                          "``Use years instead of seconds'' parameter), as soon as the porosity "
                          "exceeds the equilibrium melt fraction, and the equilibrium melt fraction "
                          "falls below the depletion. In this case, melt will freeze according to the "
                          "given rate until one of those conditions is not fulfilled anymore. The "
                          "reasoning behind this is that there should not be more melt present than "
                          "the equilibrium melt fraction, as melt production decreases with increasing "
                          "depletion, but the freezing process of melt also reduces the depletion by "
                          "the same amount, and as soon as the depletion falls below the equilibrium "
                          "melt fraction, we expect that material should melt again (no matter how "
                          "much melt is present). This is quite a simplification and not a realistic "
                          "freezing parameterization, but without tracking the melt composition, there "
                          "is no way to compute freezing rates accurately. "
                          "If this parameter is set to zero, no freezing will occur. "
                          "Note that freezing can never be faster than determined by the "
                          "``Melting time scale for operator splitting''. The product of the "
                          "``Freezing rate'' and the ``Melting time scale for operator splitting'' "
                          "defines how fast freezing occurs with respect to melting (if the "
                          "product is 0.5, melting will occur twice as fast as freezing). "
                          "Units: 1/yr or 1/s, depending on the ``Use years instead of seconds'' parameter.");
        prm.declare_entry("Melting time scale for operator splitting", "1e3",
                          Patterns::Double(0.),
                          "Because the operator splitting scheme is used, the porosity field can not "
                          "be set to a new equilibrium melt fraction instantly, but the model has to "
                          "provide a melting time scale instead. This time scale defines how fast melting "
                          "happens, or more specifically, the parameter defines the time after which "
                          "the deviation of the porosity from the equilibrium melt fraction will be "
                          "reduced to a fraction of $1/e$. So if the melting time scale is small compared "
                          "to the time step size, the reaction will be so fast that the porosity is very "
                          "close to the equilibrium melt fraction after reactions are computed. Conversely, "
                          "if the melting time scale is large compared to the time step size, almost no "
                          "melting and freezing will occur."
                          "\n\n"
                          "Also note that the melting time scale has to be larger than or equal to the reaction "
                          "time step used in the operator splitting scheme, otherwise reactions can not be "
                          "computed. "
                          "Units: yr or s, depending on the ``Use years instead of seconds'' parameter.");
        prm.declare_entry("Depletion solidus change", "200.0",
                          Patterns::Double(0.),
                          "The solidus temperature change for a depletion of 100\\%. For positive "
                          "values, the solidus gets increased for a positive peridotite field "
                          "(depletion) and lowered for a negative peridotite field (enrichment). "
                          "Scaling with depletion is linear. Only active when fractional melting "
                          "is used. "
                          "Units: $\\text{K}$.");
        prm.declare_entry("Reference permeability", "1e-8",
                          Patterns::Double(0),
                          "Reference permeability of the solid host rock."
                          "Units: \\si{\\meter\\squared}.");
        prm.declare_entry("Permeability porosity exponent n", "3",
                         Patterns::Double(),
                         "Exponent on porosity in the permeability function ,k=k0*phi^n*(1-phi)^m. "
                         "Units: none.");
        prm.declare_entry("Permeability porosity exponent m", "2",
                         Patterns::Double(0),
                         "Exponent on (1-porosity) in the permeability function ,k=k0*phi^n*(1-phi)^m. "
                         "Units: none.");

        prm.enter_subsection("Magma extraction channel indicator function");
        {
          Functions::ParsedFunction<dim>::declare_parameters(prm, 1);
          prm.declare_entry("Channel base temperature", "1.0e6",
                            Patterns::Double(),
                            "Temperature (K) defining the base of the magma extraction channel. "
                            "Points with temperature above this value are not part of the channel; "
                            "points at or below are part of the channel. A value exceeding the "
                            "maximum temperature in the model effectively puts the base at the bottom "
                            "boundary specified by the channel function.");
          prm.declare_entry("Channel porosity for permeability", "-1.0",
                            Patterns::Double(),
                            "Permeability inside the magma extraction channel is held constant at the "
                            "value k0*phi_c^3*(1-phi_c)^2, where phi_c is this porosity. A value "
                            "of -1 (default) uses the local porosity normally.");
          prm.declare_entry("Channel porosity for compaction viscosity", "-1.0",
                            Patterns::Double(),
                            "Compaction viscosity inside the melt extraction channel is held constant "
                            "at xi_0*phi_0/phi_c, where phi_c is this porosity (default=0.05) and phi_0=0.05. "
                            "A value of -1 (default) uses the local porosity normally.");
          prm.declare_entry("Channel shear viscosity", "-1.0",
                            Patterns::Double(),
                            "Shear viscosity prescribed inside the magma extraction channel. "
                            "A value of -1 (default) leaves the viscosity unchanged. "
                            "Units: Pa s.");
        }
        prm.leave_subsection();
      }

      template <int dim>
      void
      Katz2003MantleMelting<dim>::parse_parameters(ParameterHandler &prm)
      {
        A1 = prm.get_double("A1");
        A2 = prm.get_double("A2");
        A3 = prm.get_double("A3");
        B1 = prm.get_double("B1");
        B2 = prm.get_double("B2");
        B3 = prm.get_double("B3");
        C1 = prm.get_double("C1");
        C2 = prm.get_double("C2");
        C3 = prm.get_double("C3");
        r1 = prm.get_double("r1");
        r2 = prm.get_double("r2");
        beta = prm.get_double("beta");
        M_cpx = prm.get_double("Mass fraction cpx");
        peridotite_melting_entropy_change = prm.get_double("Peridotite melting entropy change");

        reference_rho_fluid = prm.get_double("Reference melt density");
        xi_0 = prm.get_double("Reference bulk viscosity");
        viscosity_fluid = prm.get_double("Reference melt viscosity");
        thermal_bulk_viscosity_exponent = prm.get_double("Thermal bulk viscosity exponent");
        alpha_phi = prm.get_double("Exponential melt weakening factor");
        extraction_depth = prm.get_double("Melt extraction depth");
        melt_compressibility = prm.get_double("Melt compressibility");
        fractional_melting = prm.get_bool("Use fractional melting");
        AssertThrow(!fractional_melting,
              ExcMessage("Fractional melting is not supported."));
        freezing_rate = prm.get_double("Freezing rate");
        melting_time_scale = prm.get_double("Melting time scale for operator splitting");
        melt_bulk_modulus_derivative = prm.get_double("Melt bulk modulus derivative");
        depletion_solidus_change = prm.get_double("Depletion solidus change");
        reference_permeability = prm.get_double("Reference permeability");
        permeability_porosity_exponent_n = prm.get_double("Permeability porosity exponent n");
        permeability_porosity_exponent_m = prm.get_double("Permeability porosity exponent m");


        prm.enter_subsection("Magma extraction channel indicator function");
        {
          try
          {
            magma_extraction_channel_indicator_function.parse_parameters(prm);
          }
          catch (...)
          {
            std::cerr << "ERROR: FunctionParser failed to parse\n"
                      << "\t'Magma extraction channel indicator function'\n"
                      << "with expression\n"
                      << "\t'" << prm.get("Function expression") << "'";
            throw;
          }
          channel_base_temperature = prm.get_double("Channel base temperature");
          channel_porosity_for_permeability = prm.get_double("Channel porosity for permeability");
          channel_porosity_for_compaction_viscosity = prm.get_double("Channel porosity for compaction viscosity");
          channel_shear_viscosity = prm.get_double("Channel shear viscosity");
        }
        prm.leave_subsection();

        if (this->convert_output_to_years() == true)
        {
          melting_time_scale *= year_in_seconds;
          freezing_rate /= year_in_seconds;
        }

        AssertThrow(melting_time_scale > 0,
                    ExcMessage("The Melting time scale for operator splitting must be larger than 0!"));

        if (fractional_melting)
          AssertThrow(freezing_rate == 0.0,
                      ExcMessage("The freezing rate is not taken into account in models with fractional melting. "
                                 "Changing its value from the default of 0.0 is not allowed."));

        if (this->get_parameters().reaction_solver_type == Parameters<dim>::ReactionSolverType::fixed_step)
        {
          AssertThrow(melting_time_scale >= this->get_parameters().reaction_time_step,
                      ExcMessage("The reaction time step " + Utilities::to_string(this->get_parameters().reaction_time_step) + " in the operator splitting scheme is too large to compute melting rates! "
                                                                                                                               "You have to choose it in such a way that it is smaller than the 'Melting time scale for "
                                                                                                                               "operator splitting' chosen in the material model, which is currently " +
                                 Utilities::to_string(melting_time_scale) + "."));

          AssertThrow(freezing_rate * this->get_parameters().reaction_time_step <= 1.0,
                      ExcMessage("The reaction time step " + Utilities::to_string(this->get_parameters().reaction_time_step) + " in the operator splitting scheme is too large to compute freezing rates! "
                                                                                                                               "You have to choose it in such a way that it is smaller than the inverse of the "
                                                                                                                               "'Freezing rate' chosen in the material model, which is currently " +
                                 Utilities::to_string(1.0 / freezing_rate) + "."));
        }

      }

      template <int dim>
      void
      Katz2003MantleMelting<dim>::update()
      {
        if (this->convert_output_to_years())
          magma_extraction_channel_indicator_function.set_time(this->get_time() / year_in_seconds);
        else
          magma_extraction_channel_indicator_function.set_time(this->get_time());
      }

    }
  }
}

// explicit instantiations
namespace aspect
{
  namespace MaterialModel
  {
    namespace ReactionModel
    {
#define INSTANTIATE(dim) \
  template class Katz2003MantleMelting<dim>;

      ASPECT_INSTANTIATE(INSTANTIATE)
#undef INSTANTIATE
    }
  }
}
