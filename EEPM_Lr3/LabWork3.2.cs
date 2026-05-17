/*  Завдання 3.2
1. 
 1) Знайти власні числа матриці А, 
 2) коефіцієнти характеристичного поліному, 
 3) її число Фробеніуса, 
 4) правий та лівий вектори Фробеніуса.
 5) Зробити висновок про продуктивність даної матриці.

 6) Для цієї матриці знайти матрицю повних витрати B.
 7) Дослідити на збіжність суму ряду E + A + A^2 + ... + A^N, 
 8) визначити N (критерій збіжності - величини елементів двох послідовних наближень відрізняються менше, ніж на 0.01)
 9) Знайти вектор цін, якщо вектор доданої вартості в цінах s = (0.4 0.25 0.2)
*/


using System;
using System.Numerics;

class Program
{
    static void Main()
    {
        double[,] a =
        {
            { 0.5, 0.4, 0.2 },
            { 0.2, 0.6, 0.3 },
            { 0.3, 0.3, 0.5 }
        };

        Console.WriteLine("Matrix A:");
        Print(a);

        double[] p = CharPoly(a);

        Console.WriteLine("\nCharacteristic polynomial:");
        Console.WriteLine($"lambda^3 {p[1]:+0.0000;-0.0000}lambda^2 {p[2]:+0.0000;-0.0000}lambda {p[3]:+0.0000;-0.0000} = 0");

        Complex[] r = Roots(p);

        Console.WriteLine("\nEigenvalues:");
        foreach (var x in r)
        {
            Console.WriteLine($"{x.Real:F6} {x.Imaginary:+0.000000;-0.000000}i");
        }

        double l = FrobeniusNumber(r);

        Console.WriteLine($"\nFrobenius number: {l:F6}");

        if (l < 1)
            Console.WriteLine("Model is productive because lambda_A < 1.");
        else
            Console.WriteLine("Model is NOT productive because lambda_A > 1.");

        double[] x1 = PowerVector(a);
        double[] x2 = PowerVector(Transpose(a));

        Console.WriteLine("\nRight Frobenius vector:");
        PrintVector(x1);

        Console.WriteLine("\nLeft Frobenius vector:");
        PrintVector(x2);

        double[,] e = Eye(3);
        double[,] ea = Sub(e, a);

        Console.WriteLine("\nMatrix E - A:");
        Print(ea);

        double[,] b = Inv3(ea);

        Console.WriteLine("\nMatrix B = (E - A)^(-1):");
        Print(b);

        Console.WriteLine("\nChecking series E + A + A^2 + ...");

        double[,] s = Eye(3);
        double[,] q = Eye(3);

        int n = 0;
        bool ok = false;

        while (n < 100)
        {
            n++;
            q = Mul(q, a);
            double[,] ns = Add(s, q);

            double d = Norm(Sub(ns, s));

            s = ns;

            Console.WriteLine($"n = {n}, difference = {d:F6}");

            if (d < 0.01)
            {
                ok = true;
                break;
            }
        }

        if (ok)
        {
            Console.WriteLine("\nSeries converged with accuracy 0.01.");
            Console.WriteLine("Sum:");
            Print(s);
        }
        else
        {
            Console.WriteLine("\nSeries did not converge with accuracy 0.01.");
            Console.WriteLine("This is expected because lambda_A > 1.");
        }
    }

    static double[] CharPoly(double[,] a)
    {
        double tr = a[0, 0] + a[1, 1] + a[2, 2];

        double m =
            a[0, 0] * a[1, 1] + a[0, 0] * a[2, 2] + a[1, 1] * a[2, 2]
            - a[0, 1] * a[1, 0]
            - a[0, 2] * a[2, 0]
            - a[1, 2] * a[2, 1];

        double d = Det3(a);

        return new double[] { 1, -tr, m, -d };
    }

    static Complex[] Roots(double[] p)
    {
        Complex[] x =
        {
            new Complex(1, 0),
            new Complex(-0.5, 0.8),
            new Complex(-0.5, -0.8)
        };

        for (int k = 0; k < 1000; k++)
        {
            for (int i = 0; i < 3; i++)
            {
                Complex q = Complex.One;

                for (int j = 0; j < 3; j++)
                {
                    if (i != j)
                        q *= x[i] - x[j];
                }

                x[i] = x[i] - Value(p, x[i]) / q;
            }
        }

        return x;
    }

    static Complex Value(double[] p, Complex x)
    {
        return p[0] * x * x * x + p[1] * x * x + p[2] * x + p[3];
    }

    static double FrobeniusNumber(Complex[] r)
    {
        double max = 0;

        foreach (var x in r)
        {
            double v = x.Magnitude;

            if (v > max)
                max = v;
        }

        return max;
    }

    static double[] PowerVector(double[,] a)
    {
        double[] x = { 1, 1, 1 };

        for (int k = 0; k < 100; k++)
        {
            double[] y = Mul(a, x);
            double s = y[0] + y[1] + y[2];

            for (int i = 0; i < 3; i++)
                x[i] = y[i] / s;
        }

        return x;
    }

    static double[,] Eye(int n)
    {
        double[,] a = new double[n, n];

        for (int i = 0; i < n; i++)
            a[i, i] = 1;

        return a;
    }

    static double[,] Add(double[,] a, double[,] b)
    {
        int n = a.GetLength(0);
        int m = a.GetLength(1);
        double[,] c = new double[n, m];

        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                c[i, j] = a[i, j] + b[i, j];

        return c;
    }

    static double[,] Sub(double[,] a, double[,] b)
    {
        int n = a.GetLength(0);
        int m = a.GetLength(1);
        double[,] c = new double[n, m];

        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                c[i, j] = a[i, j] - b[i, j];

        return c;
    }

    static double[,] Mul(double[,] a, double[,] b)
    {
        int n = a.GetLength(0);
        int m = b.GetLength(1);
        int k = a.GetLength(1);

        double[,] c = new double[n, m];

        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                for (int t = 0; t < k; t++)
                    c[i, j] += a[i, t] * b[t, j];

        return c;
    }

    static double[] Mul(double[,] a, double[] x)
    {
        int n = a.GetLength(0);
        double[] y = new double[n];

        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                y[i] += a[i, j] * x[j];

        return y;
    }

    static double[,] Transpose(double[,] a)
    {
        int n = a.GetLength(0);
        int m = a.GetLength(1);

        double[,] b = new double[m, n];

        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                b[j, i] = a[i, j];

        return b;
    }

    static double Det3(double[,] a)
    {
        return
            a[0, 0] * a[1, 1] * a[2, 2]
            + a[0, 1] * a[1, 2] * a[2, 0]
            + a[0, 2] * a[1, 0] * a[2, 1]
            - a[0, 2] * a[1, 1] * a[2, 0]
            - a[0, 1] * a[1, 0] * a[2, 2]
            - a[0, 0] * a[1, 2] * a[2, 1];
    }

    static double[,] Inv3(double[,] a)
    {
        double d = Det3(a);

        double[,] b = new double[3, 3];

        b[0, 0] = (a[1, 1] * a[2, 2] - a[1, 2] * a[2, 1]) / d;
        b[0, 1] = -(a[0, 1] * a[2, 2] - a[0, 2] * a[2, 1]) / d;
        b[0, 2] = (a[0, 1] * a[1, 2] - a[0, 2] * a[1, 1]) / d;

        b[1, 0] = -(a[1, 0] * a[2, 2] - a[1, 2] * a[2, 0]) / d;
        b[1, 1] = (a[0, 0] * a[2, 2] - a[0, 2] * a[2, 0]) / d;
        b[1, 2] = -(a[0, 0] * a[1, 2] - a[0, 2] * a[1, 0]) / d;

        b[2, 0] = (a[1, 0] * a[2, 1] - a[1, 1] * a[2, 0]) / d;
        b[2, 1] = -(a[0, 0] * a[2, 1] - a[0, 1] * a[2, 0]) / d;
        b[2, 2] = (a[0, 0] * a[1, 1] - a[0, 1] * a[1, 0]) / d;

        return b;
    }

    static double Norm(double[,] a)
    {
        double max = 0;

        for (int i = 0; i < a.GetLength(0); i++)
            for (int j = 0; j < a.GetLength(1); j++)
                if (Math.Abs(a[i, j]) > max)
                    max = Math.Abs(a[i, j]);

        return max;
    }

    static void Print(double[,] a)
    {
        for (int i = 0; i < a.GetLength(0); i++)
        {
            for (int j = 0; j < a.GetLength(1); j++)
                Console.Write($"{a[i, j],12:F6}");

            Console.WriteLine();
        }
    }

    static void PrintVector(double[] x)
    {
        for (int i = 0; i < x.Length; i++)
            Console.WriteLine($"{x[i]:F6}");
    }
}