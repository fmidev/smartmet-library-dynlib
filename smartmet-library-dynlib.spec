%bcond_with tests
%define DIRNAME dynlib
%define LIBNAME smartmet-%{DIRNAME}
%define SPECNAME smartmet-library-%{DIRNAME}

%if 0%{?rhel} && 0%{rhel} < 9
%define smartmet_boost boost169
%else
%define smartmet_boost boost
%endif

Summary: dynamic-meteorology feature detection for SmartMet
Name: %{SPECNAME}
Version: 26.12.3
Release: 2%{?dist}.fmi
License: MIT
Group: Development/Libraries
URL: https://github.com/fmidev/smartmet-library-dynlib
Source0: %{name}.tar.gz
BuildRoot: %{_tmppath}/%{name}-%{version}-%{release}-root-%(%{__id_u} -n)

BuildRequires: %{smartmet_boost}-devel
BuildRequires: gcc-c++
BuildRequires: gcc-gfortran
BuildRequires: lapack-devel
BuildRequires: make
BuildRequires: rpm-build
BuildRequires: smartmet-library-macgyver-devel >= 26.12.3
BuildRequires: smartmet-utils-devel >= 26.2.4

Requires: blas
Requires: lapack
Requires: libgfortran
#TestRequires: %{smartmet_boost}-devel
#TestRequires: gcc-c++
#TestRequires: gcc-gfortran
#TestRequires: make
#TestRequires: smartmet-library-macgyver-devel >= 26.12.3

Provides: %{SPECNAME}

%description
Feature-detection routines for dynamic meteorology, backed by the
dynlib Fortran library of Clemens Spensberger (University of Bergen).
Exposes front, jet, trough, cyclone, Rossby wave breaking, blocking,
and atmospheric river detection to C++ callers in the SmartMet
ecosystem. The upstream Fortran kernels are vendored under
third_party/dynlib/ with their original MIT licence preserved.

%prep
rm -rf $RPM_BUILD_ROOT
rm -rf %{SPECNAME}

%setup -q -n %{SPECNAME}

%build
make %{_smp_mflags}
%if %{with tests}
make test %{_smp_mflags}
%endif

%install
%makeinstall

%clean
rm -rf $RPM_BUILD_ROOT

%post -p /sbin/ldconfig
%postun -p /sbin/ldconfig

%files
%defattr(0775,root,root,0775)
%{_libdir}/libsmartmet-%{DIRNAME}.so

%package -n %{SPECNAME}-devel
Summary: development files for smartmet-library-dynlib
Provides: %{SPECNAME}-devel
Requires: %{SPECNAME} = %{version}-%{release}
Requires: lapack-devel
Requires: smartmet-library-macgyver-devel >= 26.12.3

%description -n %{SPECNAME}-devel
Headers and development files for smartmet-library-dynlib.

%files -n %{SPECNAME}-devel
%defattr(0664,root,root,0775)
%{_includedir}/smartmet/%{DIRNAME}

%changelog
* Thu Dec 3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.3-2.fmi
- Weather object detection fixes: grid spacing and orientation, cyclic global grids, cyclones and precipitation blobs, front and jet axis lines, result limits throw instead of ending the process (ABI change in the options)

* Thu Dec 3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.3-1.fmi
- Repackaged due to the ABI change of the date library in macgyver

* Wed Dec 02 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.2-1.fmi
- Fixed a crash in the convergence, deformation and vorticity line detection for fields
  varying only in y
- Rossby wave breaking detection no longer returns NaN where the gradient is undefined
- The detectors no longer write progress lines to stdout

* Fri Oct 16 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.16-1.fmi
- Fixed compiler warnings and clang-tidy findings (unused code, unreachable code, empty statements, member initialization, parameter passing, noexcept), no functional changes

* Sat Oct 03 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.3-1.fmi
- Serialize calls into the Fortran detectors

* Fri Apr 17 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> 26.4.17-1.fmi
- Initial packaging: vendored dynlib Fortran sources plus ISO_C_BINDING
  shim, exposing Jenkner-style maximum-gradient front detection to
  C++ callers
