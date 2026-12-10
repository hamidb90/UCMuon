// Vacuum ray-trace version of cylinder_g4.cc cases 2 and 3 (no Geant4 needed):
// same cylinder, same plate, same settings, straight lines instead of Geant4.
// Records the hit fraction overall and per zenith bin, to tell a difference in
// the zenith distribution from a difference in the position/azimuth sampling.
#include "UCMuGen.h"
#include "EcoMug.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>

using namespace ucmugen;
static const double kPmin = 1.0, kPmax = 1000.0, kThMax = 70.0 * kPi / 180.0;
static double sharedJ(double p, double th) {
  return flux::intensity(Spectrum::Guan, p, std::cos(th));
}
// slab test: does the line x + t d (t>=0) cross the 100 x 100 x 10 cm box?
static bool hits(double x, double y, double z, double dx, double dy, double dz) {
  const double lo[3] = {-50, -50, -5}, hi[3] = {50, 50, 5};
  const double o[3] = {x, y, z}, d[3] = {dx, dy, dz};
  double t0 = 0, t1 = 1e30;
  for (int i = 0; i < 3; ++i) {
    if (std::fabs(d[i]) < 1e-15) { if (o[i] < lo[i] || o[i] > hi[i]) return false; continue; }
    double a = (lo[i] - o[i]) / d[i], b = (hi[i] - o[i]) / d[i];
    if (a > b) std::swap(a, b);
    t0 = std::fmax(t0, a); t1 = std::fmin(t1, b);
    if (t0 > t1) return false;
  }
  return true;
}
int main(int argc, char** argv) {
  const int which = std::atoi(argv[1]);  // 2 = UCMuGen no caps, 3 = EcoMug
  const long n = std::atol(argv[2]);
  const int NB = 14;  // 5-degree bins, 0-70
  long nb[NB] = {0}, hb[NB] = {0}, h = 0;
  Generator g;
  EcoMug e;
  if (which == 2) {
    g.setSpectrum(Spectrum::Guan)
        .setEnergyRange(std::sqrt(kPmin * kPmin + kMuonMass * kMuonMass),
                        std::sqrt(kPmax * kPmax + kMuonMass * kMuonMass))
        .setThetaRange(0.0, kThMax).setSeed(std::atoi(argv[3]))
        .setSurface(std::make_shared<Cylinder>(150.0, 100.0, Vec3{0, 0, 0}, false));
  } else {
    e.SetUseCylinder(); e.SetCylinderRadius(1.5); e.SetCylinderHeight(1.0);
    e.SetCylinderCenterPosition({{0.0, 0.0, 0.0}});
    e.SetDifferentialFlux(&sharedJ);  // as in cylinder_g4.cc
    e.SetMinimumMomentum(kPmin); e.SetMaximumMomentum(kPmax);
    e.SetMinimumTheta(0.0); e.SetMaximumTheta(kThMax); e.SetSeed(std::atoi(argv[3]));
  }
  for (long i = 0; i < n; ++i) {
    double x, y, z, dx, dy, dz;
    if (which == 2) {
      const Muon mu = g.generate();
      x = mu.position.x; y = mu.position.y; z = mu.position.z;
      dx = mu.direction.x; dy = mu.direction.y; dz = mu.direction.z;
    } else {
      e.Generate();  // the call cylinder_g4.cc makes
      const auto pos = e.GetGenerationPosition();
      std::array<double, 3> p3; e.GetGenerationMomentum(p3);
      const double m = std::sqrt(p3[0] * p3[0] + p3[1] * p3[1] + p3[2] * p3[2]);
      x = pos[0] * 100; y = pos[1] * 100; z = pos[2] * 100;
      dx = p3[0] / m; dy = p3[1] / m; dz = p3[2] / m;
    }
    const double th = std::acos(-dz) * 180.0 / kPi;
    const int b = std::min(NB - 1, int(th / 5.0));
    ++nb[b];
    if (hits(x, y, z, dx, dy, dz)) { ++h; ++hb[b]; }
  }
  std::printf("CASE %d n %ld hits %ld frac %.6f%% +- %.6f%%\n", which, n, h,
              100.0 * h / n, 100.0 * std::sqrt(double(h)) / n);
  for (int b = 0; b < NB; ++b)
    std::printf("BIN %d %ld %ld\n", b, nb[b], hb[b]);
}
