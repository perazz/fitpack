    // ===========================================================================================
    // extra_methods/fpConvexNewFit.hpp (hand-maintained)
    //
    // fpCurve::new_fit calls the C function of fitpack_curve, which fits without the convexity
    // constraints. Route it through the new_points and fit overrides of this class instead.
    // ===========================================================================================

    using fpCurve::new_fit;

    /**
     * @brief Load new data and fit them. New data clear the convexity constraints: to fit with
     *        them, call new_points, set_convexity and fit.
     */
    int32_t new_fit(std::vector<double>& x, std::vector<double>& y, double* w = nullptr, double* smoothing = nullptr, int32_t* order = nullptr) override {
        new_points(x, y, w);
        return fit(smoothing, order);
    }
