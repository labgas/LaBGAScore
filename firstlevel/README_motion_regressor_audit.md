# Motion regressor audit — moved

Moved to [`VALIDATION.md#motion-regressor-audit`](VALIDATION.md#motion-regressor-audit) on 2026-12-22.

Verdict: models fitted before 2026-09-10 held the first and second derivatives of the realignment parameters instead of the parameters plus their derivatives; discoverie needed refitting (variant C, no quadratics recommended), erythritol_4b and proj_thc did not.
