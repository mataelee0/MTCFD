// Compute activity coefficients from the excess Gibbs energy.
    // Start evaluating activity at the lowest vaporization temperature.
    scalar Tvaps = Tvap_list[0];
    for (int i = 0; i < n_comp; i++)
    {
        if (Tvap_list[i] < Tvaps)
            Tvaps = Tvap_list[i];
    }

    for (int i = 0; i < n_comp; i++)
    {
        gammas[i] *= 0.0;
    }

    double R = constant::physicoChemical::R.value();

    scalarList DGDX(n_comp), GMUR(n_comp), X(n_comp);
    forAll(mesh.C(), celli)
    {
        if (T[celli] >= Tvaps && alpha1[celli] >= evaporationAlphaMin)
        {
            const scalar t = T[celli];
            const scalar logT = Foam::log(t);
            // Reset the cell workspace for the excess Gibbs energy and its derivatives.
            double G = 0.0;
            DGDX = scalar(0);
            GMUR = scalar(0);
            for (int i = 0; i < n_comp; i++)
            {
                X[i] = Xs[i][celli];
            }

            // Accumulate binary Redlich-Kister terms and composition derivatives.
            for (int i1 = 0; i1 < n_comp - 1; i1++)
                for (int i2 = i1 + 1; i2 < n_comp; i2++)
                {
                    double XX = X[i1] - X[i2];
                    double XXX = X[i1] * X[i2];
                    const auto& coeff = interactions.binary[i1][i2];
                    const scalar a = evaluateL(coeff[0], t, logT);
                    const scalar b = evaluateL(coeff[1], t, logT);
                    const scalar c = evaluateL(coeff[2], t, logT);
                    const scalar d = evaluateL(coeff[3], t, logT);
                    scalar FLA = a + b*XX + c*XX*XX + d*XX*XX*XX;
                    scalar FLB = b + c*2*XX + d*3*XX*XX;

                    if (coeff.size() > 4)
                    {
                        scalar previousPower = XX*XX*XX;
                        for (std::size_t n=4; n<coeff.size(); ++n)
                        {
                            const scalar ln = evaluateL(coeff[n], t, logT);
                            FLB += n*ln*previousPower;
                            previousPower *= XX;
                            FLA += ln*previousPower;
                        }
                    }
                    G += XXX * FLA;
                    DGDX[i1] += X[i2] * FLA + XXX * FLB;
                    DGDX[i2] += X[i1] * FLA - XXX * FLB;
                }

            // Accumulate ternary terms with the Muggianu correction.
            if (n_comp >= 3)
            {
                for (int i1 = 0; i1 < n_comp - 2; i1++)
                    for (int i2 = i1 + 1; i2 < n_comp - 1; i2++)
                        for (int i3 = i2 + 1; i3 < n_comp; i3++)
                        {
                            double X1 = X[i1];
                            double X2 = X[i2];
                            double X3 = X[i3];
                            const auto& coeff = interactions.ternary[i1][i2][i3];
                            const scalar TLL1 = evaluateL(coeff[1], t, logT);
                            const scalar TLL2 = evaluateL(coeff[2], t, logT);
                            const scalar TLL3 = evaluateL(coeff[3], t, logT);
                            double XXX = X1 * X2 * X3;
                            double TTT = TLL1 + TLL2 + TLL3;
                            double TTL1 = TLL1 - TTT / 3.0;
                            double TTL2 = TLL2 - TTT / 3.0;
                            double TTL3 = TLL3 - TTT / 3.0;
                            double TLA = evaluateL(coeff[0], t, logT) + (X1 + (1 - X1 - X2 - X3) / 3.0) * TLL1 + (X2 + (1 - X1 - X2 - X3) / 3.0) * TLL2 + (X3 + (1 - X1 - X2 - X3) / 3.0) * TLL3;

                            G += XXX * TLA;
                            DGDX[i1] += X2 * X3 * TLA + XXX * TTL1;
                            DGDX[i2] += X1 * X3 * TLA + XXX * TTL2;
                            DGDX[i3] += X1 * X2 * TLA + XXX * TTL3;
                        }
            }

            // Use the first element as the reference for chemical potential differences.
            for (int k = 0; k < n_comp; k++)
            {
                GMUR[k] += G;
                for (int j = 1; j < n_comp; j++)
                {
                    if (k == j)
                    {
                        GMUR[k] += (1 - X[j]) * (DGDX[j] - DGDX[0]);
                    }
                    else
                    {
                        GMUR[k] += -X[j] * (DGDX[j] - DGDX[0]);
                    }
                }
            }

            // Convert excess chemical potentials to activity coefficients.
            for (int i = 0; i < n_comp; i++)
            {
                gammas[i][celli] = Foam::exp(GMUR[i] / R / T[celli]);
            }

        }
    }
