/*
 * Independent energy reference for iga-nurbs-surface3d-general.in.
 * Uses Cox-de Boor recursion, homogeneous Taylor division of rational bases,
 * classical first/second fundamental forms and complex-step differentiation.
 * No OOFEM code or libraries are used. Run generate_nurbs_surface.ps1 to
 * regenerate the input, loads and reaction references (System.Numerics only).
 */
using System;
using System.Numerics;
using System.Collections.Generic;
public static class NurbsSurfaceEnergyReference
{
    public const int Count = 20;
    public static double[] Weights = new double[Count];
    public static double[,] X = new double[Count, 3], D = new double[Count, 3];
    static double[] U = { 0, 0, 0, .42, 1, 1, 1 }, V = { 0, 0, 0, 0, .37, 1, 1, 1, 1 };
    class Point
    {
        public double[] du = new double[Count], dv = new double[Count], duu = new double[Count],
                        duv = new double[Count], dvv = new double[Count];
        public double inv11, inv12, inv22, det, weight, h0;
    }
    static List<Point> points = new List<Point>();
    static double Basis(int i, int p, double u, double[] k, int derivative)
    {
        if (derivative > p)
            return 0;
        if (p == 0)
            return k[i] <= u && u < k[i + 1] ? 1 : 0;
        double a = k[i + p] - k[i], b = k[i + p + 1] - k[i + 1];
        if (derivative > 0)
            return (a == 0 ? 0 : p / a * Basis(i, p - 1, u, k, derivative - 1)) -
                   (b == 0 ? 0 : p / b * Basis(i + 1, p - 1, u, k, derivative - 1));
        return (a == 0 ? 0 : (u - k[i]) / a * Basis(i, p - 1, u, k, 0)) +
               (b == 0 ? 0 : (k[i + p + 1] - u) / b * Basis(i + 1, p - 1, u, k, 0));
    }
    // Taylor coefficient order: value, u, v, uu/2!, uv, vv/2!.
    static readonly int[] ex = { 0, 1, 0, 2, 1, 0 }, ey = { 0, 0, 1, 0, 1, 2 };
    static int Coefficient(int x, int y)
    {
        for (int i = 0; i < 6; i++)
            if (ex[i] == x && ey[i] == y)
                return i;
        return -1;
    }
    // Homogeneous bivariate Taylor polynomials: divide numerator jets by the summed weight jet.
    static void FillPoint(Point p, double u, double v)
    {
        double[,] a = new double[Count, 6];
        double[] w = new double[6];
        for (int j = 0; j < 5; j++)
            for (int i = 0; i < 4; i++)
                for (int k = 0; k < 6; k++)
                {
                    int n = 4 * j + i;
                    double factor = (ex[k] == 2 || ey[k] == 2) ? 0.5 : 1.0;
                    a[n, k] = Weights[n] * factor * Basis(i, 2, u, U, ex[k]) * Basis(j, 3, v, V, ey[k]);
                    w[k] += a[n, k];
                }
        for (int n = 0; n < Count; n++)
        {
            double[] q = new double[6];
            for (int k = 0; k < 6; k++)
            {
                double value = a[n, k];
                for (int t = 1; t < 6; t++)
                    if (ex[t] <= ex[k] && ey[t] <= ey[k])
                    {
                        int index = Coefficient(ex[k] - ex[t], ey[k] - ey[t]);
                        if (index >= 0)
                            value -= w[t] * q[index];
                    }
                q[k] = value / w[0];
            }
            p.du[n] = q[1];
            p.dv[n] = q[2];
            p.duu[n] = 2 * q[3];
            p.duv[n] = q[4];
            p.dvv[n] = 2 * q[5];
        }
    }
    static Complex Dot(Complex[] a, Complex[] b)
    {
        // Bilinear, not Hermitian: the analytic continuation is needed for complex-step forces.
        Complex s = 0;
        for (int i = 0; i < 3; i++)
            s += a[i] * b[i];
        return s;
    }
    static Complex[] Cross(Complex[] a, Complex[] b)
    {
        return new Complex[] { a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                               a[0] * b[1] - a[1] * b[0] };
    }
    static Complex[][] Derivatives(Point p, Complex[,] d)
    {
        // Parametric current tangents and second derivatives: x_u, x_v, x_uu, x_uv, x_vv.
        Complex[][] z = { new Complex[3], new Complex[3], new Complex[3], new Complex[3], new Complex[3] };
        double[][] n = { p.du, p.dv, p.duu, p.duv, p.dvv };
        for (int a = 0; a < Count; a++)
            for (int k = 0; k < 3; k++)
            {
                Complex y = X[a, k] + d[a, k];
                for (int b = 0; b < 5; b++)
                    z[b][k] += n[b][a] * y;
            }
        return z;
    }
    static Complex MeanCurvature(Complex[][] z)
    {
        Complex aa = Dot(z[0], z[0]), ab = Dot(z[0], z[1]), bb = Dot(z[1], z[1]), det = aa * bb - ab * ab;
        Complex[] n = Cross(z[0], z[1]);
        Complex norm = Complex.Sqrt(Dot(n, n));
        for (int i = 0; i < 3; i++)
            n[i] /= norm;
        return (bb * Dot(n, z[2]) - 2 * ab * Dot(n, z[3]) + aa * Dot(n, z[4])) / (2 * det);
    }
    public static void Initialize()
    {
        for (int a = 0; a < Count; a++)
            Weights[a] = 1 + .45 * Math.Sin(.7 * (a + 1)) + .1 * (a % 3);
        double[] axis = { .3, -.7, .6 };
        double len = Math.Sqrt(.94);
        for (int k = 0; k < 3; k++)
            axis[k] /= len;
        double c = Math.Cos(.83), s = Math.Sin(.83);
        for (int j = 0; j < 5; j++)
            for (int i = 0; i < 4; i++)
            {
                int t = j * 4 + i;
                double a = i / 3.0, b = j / 4.0;
                double[] r = { a + .12 * b + .07 * a * b, b + .05 * a * a - .03 * a * b,
                               .25 * a * a - .18 * b * b + .22 * a * b + .04 * a * a * b };
                double ar = axis[0] * r[0] + axis[1] * r[1] + axis[2] * r[2];
                double[] cr = { axis[1] * r[2] - axis[2] * r[1], axis[2] * r[0] - axis[0] * r[2],
                                axis[0] * r[1] - axis[1] * r[0] };
                for (int k = 0; k < 3; k++)
                    X[t, k] = c * r[k] + s * cr[k] + (1 - c) * ar * axis[k] + .1 * (k - 1);
                D[t, 0] = .09 * a + .025 * Math.Sin(2.1 * b) + .04 * a * b;
                D[t, 1] = -.055 * b + .03 * a * a - .02 * a * b;
                D[t, 2] = .08 * a * b + .035 * Math.Cos(1.7 * a + .4 * b) - .01 * b * b;
            }
        points.Clear();
        double[] q = { -.8611363115940526, -.3399810435848563, .3399810435848563, .8611363115940526 },
                 w = { .34785484513745385, .6521451548625461, .6521451548625461, .34785484513745385 },
                 ku = { 0, .42, 1 }, kv = { 0, .37, 1 };
        for (int sv = 0; sv < 2; sv++)
            for (int su = 0; su < 2; su++)
                for (int j = 0; j < 4; j++)
                    for (int i = 0; i < 4; i++)
                    {
                        double u = (ku[su] + ku[su + 1]) / 2 + (ku[su + 1] - ku[su]) * q[i] / 2,
                               v = (kv[sv] + kv[sv + 1]) / 2 + (kv[sv + 1] - kv[sv]) * q[j] / 2;
                        Point p = new Point();
                        FillPoint(p, u, v);
                        Complex[][] z = Derivatives(p, new Complex[Count, 3]);
                        double aa = Dot(z[0], z[0]).Real, ab = Dot(z[0], z[1]).Real,
                               bb = Dot(z[1], z[1]).Real;
                        p.det = aa * bb - ab * ab;
                        p.inv11 = bb / p.det;
                        p.inv12 = -ab / p.det;
                        p.inv22 = aa / p.det;
                        p.weight = Math.Sqrt(p.det) * w[i] * w[j] * (ku[su + 1] - ku[su]) *
                                   (kv[sv + 1] - kv[sv]) / 4;
                        p.h0 = MeanCurvature(z).Real;
                        points.Add(p);
                    }
    }
    public static Complex Energy(Complex[,] d, int h0Mode, bool full)
    {
        Complex energy = 0;
        foreach (Point p in points)
        {
            Complex[][] z = Derivatives(p, d);
            Complex aa = Dot(z[0], z[0]), ab = Dot(z[0], z[1]), bb = Dot(z[1], z[1]);
            Complex J = Complex.Sqrt((aa * bb - ab * ab) / p.det),
                    F2 = p.inv11 * aa + 2 * p.inv12 * ab + p.inv22 * bb, H = MeanCurvature(z);
            double h0 = h0Mode == 1 ? p.h0 : h0Mode == 2 ? .31 : 0;
            Complex e = .35 * J * (H - h0) * (H - h0);
            if (full)
            {
                Complex log = Complex.Log(J);
                e += .4 * J + .2 * Complex.Sqrt(F2) + .5 * (F2 / 2 - 1 - log) + .3 * log * log +
                     .15 * (J - 1) * (J - 1);
            }
            energy += p.weight * e;
        }
        return energy;
    }
    public static Complex[,] AsComplex(double[,] d)
    {
        Complex[,] z = new Complex[Count, 3];
        for (int a = 0; a < Count; a++)
            for (int k = 0; k < 3; k++)
                z[a, k] = d[a, k];
        return z;
    }
    public static double[] Position(double u, double v)
    {
        double[] y = new double[3];
        double w = 0.0;
        for (int j = 0; j < 5; j++)
            for (int i = 0; i < 4; i++)
            {
                int a = 4 * j + i;
                double n = Weights[a] * Basis(i, 2, u, U, 0) * Basis(j, 3, v, V, 0);
                w += n;
                for (int k = 0; k < 3; k++)
                    y[k] += n * X[a, k];
            }
        for (int k = 0; k < 3; k++)
            y[k] /= w;
        return y;
    }
    public static double[] Curvature(double u, double v, double[,] d)
    {
        Point p = new Point();
        FillPoint(p, u, v);
        Complex[][] r = Derivatives(p, new Complex[Count, 3]), z = Derivatives(p, AsComplex(d));
        double aa = Dot(r[0], r[0]).Real, ab = Dot(r[0], r[1]).Real, bb = Dot(r[1], r[1]).Real,
               det = aa * bb - ab * ab;
        double[] d1 = new double[3], d2 = new double[3];
        for (int k = 0; k < 3; k++)
        {
            d1[k] = (bb * r[0][k].Real - ab * r[1][k].Real) / det;
            d2[k] = (aa * r[1][k].Real - ab * r[0][k].Real) / det;
        }
        Complex[] n = Cross(z[0], z[1]);
        Complex norm = Complex.Sqrt(Dot(n, n));
        for (int k = 0; k < 3; k++)
            n[k] /= norm;
        double b11 = Dot(n, z[2]).Real, b12 = Dot(n, z[3]).Real, b22 = Dot(n, z[4]).Real;
        double[] K = new double[9];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                K[3 * i + j] =
                    -b11 * d1[i] * d1[j] - b12 * (d1[i] * d2[j] + d2[i] * d1[j]) - b22 * d2[i] * d2[j];
        return K;
    }
    public static double EnergyReal(double[,] d, int mode, bool full)
    {
        return Energy(AsComplex(d), mode, full).Real;
    }
    public static double[,] Forces(double[,] d, int mode, bool full)
    {
        Complex[,] z = AsComplex(d);
        double[,] f = new double[Count, 3];
        double h = 1e-25;
        for (int a = 0; a < Count; a++)
            for (int k = 0; k < 3; k++)
            {
                z[a, k] += new Complex(0, h);
                f[a, k] = Energy(z, mode, full).Imaginary / h;
                z[a, k] = d[a, k];
            }
        return f;
    }
    public static double[,] Hessian(double[,] d, int mode, bool full)
    {
        double[,] K = new double[60, 60], z = (double[,])d.Clone();
        double h = 2e-4;
        for (int c = 0; c < 60; c++)
        {
            int a = c / 3, k = c % 3;
            double value = z[a, k];
            z[a, k] = value + 2 * h;
            double[,] pp = Forces(z, mode, full);
            z[a, k] = value + h;
            double[,] p = Forces(z, mode, full);
            z[a, k] = value - h;
            double[,] m = Forces(z, mode, full);
            z[a, k] = value - 2 * h;
            double[,] mm = Forces(z, mode, full);
            z[a, k] = value;
            for (int r = 0; r < 60; r++)
                K[r, c] = (-pp[r / 3, r % 3] + 8 * p[r / 3, r % 3] - 8 * m[r / 3, r % 3] + mm[r / 3, r % 3]) /
                          (12 * h);
        }
        return K;
    }
}
