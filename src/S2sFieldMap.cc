// -*- C++ -*-

#include "S2sFieldMap.hh"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include <std_ostream.hh>

#include "FuncName.hh"

#define DebugDisp 0
#if DebugDisp
#include <TCanvas.h>
#include <TH1.h>
#include <TH2.h>
#endif

namespace
{
constexpr Double_t kGridTolFrac = 1.e-6;
}

//_____________________________________________________________________________
S2sFieldMap::S2sFieldMap(const TString& file_name)
  : m_is_ready(false),
    m_file_name(file_name),
    B(),
    Nx(0),
    Ny(0),
    Nz(0),
    X0(0.),
    Y0(0.),
    Z0(0.),
    dX(0.),
    dY(0.),
    dZ(0.),
    // Explicit field-off default so Initialize never reads an unset scale.
    valueMeasure(0.),
    valueCalc(0.)
{
}

//_____________________________________________________________________________
S2sFieldMap::S2sFieldMap(const TString& file_name, const Double_t measure, const Double_t calc)
  : m_is_ready(false),
    m_file_name(file_name),
    B(),
    Nx(0),
    Ny(0),
    Nz(0),
    X0(0.),
    Y0(0.),
    Z0(0.),
    dX(0.),
    dY(0.),
    dZ(0.),
    valueMeasure(measure),
    valueCalc(calc)
{
}

//_____________________________________________________________________________
S2sFieldMap::~S2sFieldMap()
{
  ClearField();
}

//_____________________________________________________________________________
void
S2sFieldMap::ResetState()
{
  ClearField();
  Nx = Ny = Nz = 0;
  X0 = Y0 = Z0 = 0.;
  dX = dY = dZ = 0.;
  m_is_ready = false;
}

//_____________________________________________________________________________
Bool_t
S2sFieldMap::FailInit(const TString& where, const TString& message)
{
  hddaq::cerr << FUNC_NAME << " " << m_file_name
              << " [" << where << "] " << message << std::endl;
  ResetState();
  return false;
}

//_____________________________________________________________________________
Bool_t
S2sFieldMap::Initialize()
{
  std::ifstream ifs(m_file_name.Data());
  if (!ifs.is_open()) {
    hddaq::cerr << FUNC_NAME << " file open fail : "
                << m_file_name << std::endl;
    return false;
  }

  if (m_is_ready) {
    hddaq::cerr << FUNC_NAME
                << " already initialied" << std::endl;
    return false;
  }

  ResetState();

  if (!(ifs >> Nx >> Ny >> Nz >> X0 >> Y0 >> Z0 >> dX >> dY >> dZ)) {
    return FailInit("header", "invalid format");
  }

  if (Nx <= 0 || Ny <= 0 || Nz <= 0) {
    return FailInit("header",
                    Form("Nx, Ny, Nz must be positive (got %d %d %d)",
                         Nx, Ny, Nz));
  }
  if (!std::isfinite(X0) || !std::isfinite(Y0) || !std::isfinite(Z0) ||
      !std::isfinite(dX) || !std::isfinite(dY) || !std::isfinite(dZ)) {
    return FailInit("header", "origin or spacing is not finite");
  }
  if (dX == 0. || dY == 0. || dZ == 0.) {
    return FailInit("header", "spacing dX, dY, dZ must be non-zero");
  }

  // Explicit zero scale: keep legacy field-off path (init ok, not ready).
  // Allocate a zero grid so GetFieldValue stays safe with header dimensions.
  if (valueCalc == 0. || valueMeasure == 0.) {
    if (!std::isfinite(valueCalc) || !std::isfinite(valueMeasure)) {
      return FailInit("scale",
                      Form("non-finite scale (Calc=%g Measure=%g)",
                           valueCalc, valueMeasure));
    }
    B.assign(static_cast<std::size_t>(Nx),
             std::vector<std::vector<XYZ>>(
               static_cast<std::size_t>(Ny),
               std::vector<XYZ>(static_cast<std::size_t>(Nz), XYZ{0., 0., 0.})));
    hddaq::cout << FUNC_NAME << " S2sField is zero : "
                << " Calc = " << valueCalc
                << " Measure = " << valueMeasure << std::endl
                << " -> skip reading fieldmap" << std::endl;
    m_is_ready = false;
    return true;
  }
  if (!std::isfinite(valueCalc) || !std::isfinite(valueMeasure)) {
    return FailInit("scale",
                    Form("non-finite scale (Calc=%g Measure=%g)",
                         valueCalc, valueMeasure));
  }
  const Double_t factor = valueMeasure / valueCalc;
  if (!std::isfinite(factor)) {
    return FailInit("scale",
                    Form("non-finite scale ratio Measure/Calc=%g/%g",
                         valueMeasure, valueCalc));
  }

  const Long64_t n_expected =
    static_cast<Long64_t>(Nx) * static_cast<Long64_t>(Ny) *
    static_cast<Long64_t>(Nz);
  if (n_expected <= 0) {
    return FailInit("header", "grid size overflow or empty");
  }

  B.assign(static_cast<std::size_t>(Nx),
           std::vector<std::vector<XYZ>>(
             static_cast<std::size_t>(Ny),
             std::vector<XYZ>(static_cast<std::size_t>(Nz), XYZ{0., 0., 0.})));
  std::vector<char> filled(static_cast<std::size_t>(n_expected), 0);

  hddaq::cout << " reading fieldmap " << std::flush;

#if DebugDisp
  auto h1 = new TH2D("h1", "By; Z [cm]; X[cm]",
                     900/2, -590, 310,
                     800/2, -200, 600);
  h1->SetStats(0);
#endif

  const Double_t tol_x = kGridTolFrac * std::abs(dX);
  const Double_t tol_y = kGridTolFrac * std::abs(dY);
  const Double_t tol_z = kGridTolFrac * std::abs(dZ);

  Long64_t n_read = 0;
  for (;;) {
    Double_t x = 0., y = 0., z = 0., bx = 0., by = 0., bz = 0.;
    if (!(ifs >> x >> y >> z >> bx >> by >> bz)) {
      if (ifs.eof() && !ifs.bad())
        break;
      return FailInit(Form("line %lld", static_cast<long long>(n_read + 1)),
                      "invalid data row or premature end of file");
    }
    ++n_read;
    if (n_read % 1000000 == 0)
      hddaq::cout << "." << std::flush;

    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z) ||
        !std::isfinite(bx) || !std::isfinite(by) || !std::isfinite(bz)) {
      return FailInit(Form("line %lld", static_cast<long long>(n_read)),
                      "non-finite position or field value");
    }

    const Int_t ix = static_cast<Int_t>(std::llround((x - X0) / dX));
    const Int_t iy = static_cast<Int_t>(std::llround((y - Y0) / dY));
    const Int_t iz = static_cast<Int_t>(std::llround((z - Z0) / dZ));
    if (ix < 0 || ix >= Nx || iy < 0 || iy >= Ny || iz < 0 || iz >= Nz) {
      return FailInit(Form("line %lld", static_cast<long long>(n_read)),
                      Form("grid index out of range (%d,%d,%d)", ix, iy, iz));
    }

    const Double_t x_exp = X0 + dX * ix;
    const Double_t y_exp = Y0 + dY * iy;
    const Double_t z_exp = Z0 + dZ * iz;
    if (std::abs(x - x_exp) > tol_x ||
        std::abs(y - y_exp) > tol_y ||
        std::abs(z - z_exp) > tol_z) {
      return FailInit(Form("line %lld", static_cast<long long>(n_read)),
                      "coordinates do not match grid axes");
    }

    const Long64_t flat =
      (static_cast<Long64_t>(ix) * Ny + iy) * Nz + iz;
    if (filled[static_cast<std::size_t>(flat)]) {
      return FailInit(Form("line %lld", static_cast<long long>(n_read)),
                      Form("duplicate cell (%d,%d,%d)", ix, iy, iz));
    }
    filled[static_cast<std::size_t>(flat)] = 1;

    B[static_cast<std::size_t>(ix)][static_cast<std::size_t>(iy)]
     [static_cast<std::size_t>(iz)].x = bx * factor;
    B[static_cast<std::size_t>(ix)][static_cast<std::size_t>(iy)]
     [static_cast<std::size_t>(iz)].y = by * factor;
    B[static_cast<std::size_t>(ix)][static_cast<std::size_t>(iy)]
     [static_cast<std::size_t>(iz)].z = bz * factor;

#if DebugDisp
    if (TMath::Abs(y) < 1.) h1->Fill(z, x, by);
#endif
  }

  if (n_read != n_expected) {
    return FailInit("data",
                    Form("expected %lld cells, got %lld",
                         static_cast<long long>(n_expected),
                         static_cast<long long>(n_read)));
  }
  for (Long64_t i = 0; i < n_expected; ++i) {
    if (!filled[static_cast<std::size_t>(i)]) {
      return FailInit("data",
                      Form("missing cell flat-index %lld",
                           static_cast<long long>(i)));
    }
  }

#if DebugDisp
  auto c1 = new TCanvas("c1", "c1", 900, 800);
  h1->Draw("colz");
  c1->Print("c1.pdf");
#endif

  hddaq::cout << " done" << std::endl;
  m_is_ready = true;
  return true;
}

//_____________________________________________________________________________
Bool_t
S2sFieldMap::GetFieldValue(const Double_t pointCM[3],
                              Double_t* BfieldTesla) const
{
  Double_t xt = pointCM[0];
  Double_t yt = pointCM[1];
  Double_t zt = pointCM[2];

  Int_t ix1, ix2, iy1, iy2, iz1, iz2;
  ix1 = Int_t((xt-X0)/dX);
  iy1 = Int_t((yt-Y0)/dY);
  iz1 = Int_t((zt-Z0)/dZ);

  Double_t wx1, wx2, wy1, wy2, wz1, wz2;
  if (ix1<0) { ix1=ix2=0; wx1=1.; wx2=0.; }
  else if (ix1>=Nx-1) { ix1=ix2=Nx-1; wx1=1.; wx2=0.; }
  else { ix2=ix1+1; wx1=(X0+dX*ix2-xt)/dX; wx2=1.-wx1; }

  if (iy1<0) { iy1=iy2=0; wy1=1.; wy2=0.; }
  else if (iy1>=Ny-1) { iy1=iy2=Ny-1; wy1=1.; wy2=0.; }
  else { iy2=iy1+1; wy1=(Y0+dY*iy2-yt)/dY; wy2=1.-wy1; }

  if (iz1<0) { iz1=iz2=0; wz1=1.; wz2=0.; }
  else if (iz1>=Nz-1) { iz1=iz2=Nz-1; wz1=1.; wz2=0.; }
  else { iz2=iz1+1; wz1=(Z0+dZ*iz2-zt)/dZ; wz2=1.-wz1; }

  Double_t bx1 = wx1*wy1*B[ix1][iy1][iz1].x + wx1*wy2*B[ix1][iy2][iz1].x
    + wx2*wy1*B[ix2][iy1][iz1].x + wx2*wy2*B[ix2][iy2][iz1].x;
  Double_t bx2 = wx1*wy1*B[ix1][iy1][iz2].x + wx1*wy2*B[ix1][iy2][iz2].x
    + wx2*wy1*B[ix2][iy1][iz2].x + wx2*wy2*B[ix2][iy2][iz2].x;
  Double_t bx  = wz1*bx1 + wz2*bx2;

  Double_t by1 = wx1*wy1*B[ix1][iy1][iz1].y + wx1*wy2*B[ix1][iy2][iz1].y
    + wx2*wy1*B[ix2][iy1][iz1].y + wx2*wy2*B[ix2][iy2][iz1].y;
  Double_t by2 = wx1*wy1*B[ix1][iy1][iz2].y + wx1*wy2*B[ix1][iy2][iz2].y
    + wx2*wy1*B[ix2][iy1][iz2].y + wx2*wy2*B[ix2][iy2][iz2].y;
  Double_t by  = wz1*by1 + wz2*by2;

  Double_t bz1 = wx1*wy1*B[ix1][iy1][iz1].z + wx1*wy2*B[ix1][iy2][iz1].z
    + wx2*wy1*B[ix2][iy1][iz1].z + wx2*wy2*B[ix2][iy2][iz1].z;
  Double_t bz2 = wx1*wy1*B[ix1][iy1][iz2].z + wx1*wy2*B[ix1][iy2][iz2].z
    + wx2*wy1*B[ix2][iy1][iz2].z + wx2*wy2*B[ix2][iy2][iz2].z;
  Double_t bz  = wz1*bz1 + wz2*bz2;

  //Default
  BfieldTesla[0] = bx;
  BfieldTesla[1] = by;
  BfieldTesla[2] = bz;

  return true;
}

//_____________________________________________________________________________
void
S2sFieldMap::ClearField()
{
  // Use B.size(), not Nx/Ny: header may be set before B is allocated.
  B.clear();
}
