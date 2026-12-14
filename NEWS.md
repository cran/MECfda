
# **Changelog**

## **Version 0.3.1**

**Maintainer:** Heyang Ji

**Previous Version:** 0.3.0

### **Bug Fix**

- Fixed issues affecting estimation in `ME.fcLR_IV()`.

## **Version 0.3.0**

**Maintainer:** Heyang Ji  

**Previous Version:** 0.2.1  

### **Feature Enhancements**

- Added support for functional principal component (FPC) basis expansion in `ME.fcQR_IV.SIMEX()`.

### **Bug Fix**

- Fixed FPC coefficient curves and predictions in `fcRegression()` and `fcQR()` with multiple functional covariates by retaining each covariate's own basis, including when their FPC counts differ.
- Preserve the original time domain when constructing FPC bases so that expansion, instrument projection, prediction, and coefficient curve evaluation work on non-default intervals.
- Allow FPC expansion on interior observation grids, including the default midpoint grid, while preserving observation locations and rejecting points outside the declared domain.
- Removed a redundant random-intercept variance component from Gaussian MP_MEM calibration for both odd and even time windows.
- Register both S3 and S4 plot methods for Fourier, B-spline and numeric basis series so that calls through `graphics::plot()` also work.

### **Interface Improvements**

- Improved input validation for the some arguments in several functions by using `match.arg()`.
- Basis-count arguments in `FPC_basis_expansion()`, `fourier_basis_expansion()`, and `bspline_basis_expansion()` no longer require explicit `integer` inputs; values are automatically converted to integers.
- Convert `df` to an integer in the `bspline_basis()` constructor.
- Use base R `missing()` instead of `methods::hasArg()` to check omitted arguments.
- Define `basis2fun()` explicitly as an S4 generic and register S3 methods for `fc.beta()`, including dispatch for subclasses of `fcRegression` and `fcQR`.
- Declare S4 class dependencies with roxygen2 `@include` tags so that class definitions load before their methods.

### **Documentation**

- Fixed documentation errors and improved clarity.
- Clarified SIMEX coefficient return types and `basis.order` for Fourier, B-spline, and FPC bases, including per-covariate values and automatic defaults where applicable.

## **Version 0.2.1**

**Maintainer:** Heyang Ji  

**Previous Version:** 0.2.0  

### **Bug Fix**

- Fixed an issue in the `ME.fcQR_CLS` function where the `data.Z` argument did not support data frames containing non-numeric variables.

### **Visualization**

- Enhanced the `plot` function for basis function series, providing more options and greater flexibility for visualization.

### **Documentation**

- Improved the clarity of the documentation.


## **Version 0.2.0**  

**Maintainer:** Heyang Ji  

**Previous Version:** 0.1.0  

### **New Features**  
- Added classes and functions required for basis expansion using **Functional Principal Component (FPC)** basis, including:  
  - **S4 classes**: `numeric_basis`, `numericBasis_series`.  
  - **S4 class methods**: `plot.numeric_series`.  
  - **Functions**: `FPC_basis_expansion()`, `numeric_basis_expansion()`, `numericBasisSeries2fun()`.  

### **Enhancements & Compatibility Improvements**  
- Enhanced existing functions to support the newly introduced FPC basis expansion:  
  - Added an option to use the FPC basis in **scalar-on-function regression functions**, `fcRegression` and `fcQR`.  
  - Updated **s3 methods** `predict.fcRegression` and `predict.fcQR` to support FPC basis.  
  - Extended the **generic function** `basis2fun` with new methods.  

### **New Utility Functions**  
- Introduced two functions for generating synthetic test datasets:  
  - `MECfda_simDataGen_fcReg`  
  - `MECfda_simDataGen_ME`  

### **Bug Fixes**  
- Fixed an issue in `bspline_basis_expansion` and `fourier_basis_expansion` where the numerical integration step did not properly handle **non-default integration intervals**.  

### **Other Improvements**  
- Added the function `MEM_X_hat()`, which returns $\hat X(t)$ used in `ME.fcRegression_MEM`.  
- Removed the package dependency on **stringr**.  
- Updated and refined the **help documentation** and **vignette** content.  
- Corrected **author roles** in the author list.  
