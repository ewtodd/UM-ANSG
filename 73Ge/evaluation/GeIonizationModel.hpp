// The germanium ionization models that ModifiedLindhard.cpp fits: Lindhard's
// yield in the parameterization of Lewin and Smith, Astropart. Phys. 6, 87
// (1996), and the excess-ionization model of Kavner et al.,
// E_ee = Q_L(kappa, E_nr) E_nr + eta* W.
#ifndef GE_IONIZATION_MODEL_HPP
#define GE_IONIZATION_MODEL_HPP

#include <Rtypes.h>
#include <TMath.h>

namespace GeIonizationModel {

const Double_t GE_Z = 32;
// Germanium's standard atomic weight.
const Double_t GE_A = 72.63;
// The pair-creation energy Kavner et al. use for Ge at 77 K.
const Double_t PAIR_ENERGY_KEV = 0.00296;

// Lindhard's electronic-stopping coefficient for a recoil in its own
// element, k = 0.133 Z^(2/3) A^(-1/2) (Mat. Fys. Medd. Dan. Vid. Selsk. 33,
// no. 10, p. 6), 0.1573 for germanium.
inline Double_t NominalKappa() {
  return 0.133 * TMath::Power(GE_Z, 2.0 / 3.0) / TMath::Sqrt(GE_A);
}

inline Double_t LindhardQ(Double_t recoil_kev, Double_t kappa) {
  Double_t epsilon = 11.5 * recoil_kev * TMath::Power(GE_Z, -7.0 / 3.0);
  Double_t g = 3.0 * TMath::Power(epsilon, 0.15) +
               0.7 * TMath::Power(epsilon, 0.6) + epsilon;
  return kappa * g / (1.0 + kappa * g);
}

// Kavner et al.'s Eq. 8 rolls the excess off below an energy scale E_0 as
// 1 - exp(-E_nr / E_0); they take E_0 below the 254 eV capture recoil and fit
// the excess as a constant, which roll_off_kev = 0 gives.
inline Double_t IonizationKeV(Double_t recoil_kev, Double_t kappa, Double_t eta,
                              Double_t roll_off_kev = 0) {
  Double_t excess_kev = eta * PAIR_ENERGY_KEV;
  if (roll_off_kev > 0)
    excess_kev *= 1.0 - TMath::Exp(-recoil_kev / roll_off_kev);
  return LindhardQ(recoil_kev, kappa) * recoil_kev + excess_kev;
}

} // namespace GeIonizationModel

#endif
