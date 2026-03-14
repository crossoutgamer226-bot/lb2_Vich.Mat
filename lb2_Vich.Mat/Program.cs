using System;
using System.Text;

namespace NumericalMethodsLab2
{
    class Program
    {
        private const int TotalWidth = 80;

        static void Main(string[] args)
        {
            Console.OutputEncoding = Encoding.UTF8;

            // --- ЗАДАНИЕ 1: МЕТОД ГАУССА ---
            PrintSectionTitle("ЗАДАНИЕ 1: МЕТОД ГАУССА (32-BIT FLOAT)");

            // СЛАУ 1 (Вариант 5)
            float[,] A1 = {
                { 10, 20, 30 },
                { 40, 80.00001f, 60 },
                { 5, -15, 25 }
            };
            float[] b1 = { 60, 180.00001f, 15 };

            Console.WriteLine(" >>> ИСХОДНАЯ СЛАУ 1 (ВАРИАНТ 5):");
            PrintBookMatrix(A1, b1);

            Console.WriteLine("\n [1.1] РЕШЕНИЕ БЕЗ ВЫБОРА ГЛАВНОГО ЭЛЕМЕНТА:");
            SolveGauss(A1, b1, false);

            Console.WriteLine("\n [1.2] РЕШЕНИЕ С ВЫБОРОМ ГЛАВНОГО ЭЛЕМЕНТА:");
            SolveGauss(A1, b1, true);

            Console.WriteLine("\n ОБЪЯСНЕНИЕ: Без выбора ГЭ малая разность (80.00001 - 80) приводит к делению на");
            Console.WriteLine(" крайне малое число, что во float вызывает резкий рост погрешности.");

            // --- ЗАДАНИЕ 2: МЕТОД ПРОСТЫХ ИТЕРАЦИЙ ---
            PrintSectionTitle("ЗАДАНИЕ 2: МЕТОД ПРОСТЫХ ИТЕРАЦИЙ (МПИ)");

            // ИСХОДНАЯ СЛАУ 2 (из таблицы, без перестановок)
            float[,] A2Original = {
                { 1,  2, 15,  1 },
                { -1, 3,  2, 20 },
                { 10, 1,  1,  1 },
                { 2, 14,  3, -2 }
            };
            float[] b2 = { 19, 24, 13, 17 };

            Console.WriteLine(" >>> ИСХОДНАЯ СЛАУ 2 (БЕЗ ПРЕОБРАЗОВАНИЙ):");
            PrintBookMatrix(A2Original, b2);

            Console.WriteLine("\n [2.1] ПОПЫТКА РЕШЕНИЯ ИСХОДНОЙ СИСТЕМЫ (БЕЗ ПРОВЕРКИ (2.5), КРИТЕРИЙ (2.9)):");
            SolveSimpleIteration(
                A2Original, b2,
                eps: 0.001f,
                checkConvergenceCondition: false, // условие (2.5) не контролируем
                useCriterion28: false,            // используем чисто (2.9)
                maxIter: 1000,
                verbose: true
            );

            // Преобразованная (переставленная) СЛАУ 2 для диагонального преобладания
            float[,] A2 = {
                { 10, 1,  1,  1 },
                { 2, 14,  3, -2 },
                { 1,  2, 15,  1 },
                { -1, 3,  2, 20 }
            };

            Console.WriteLine("\n >>> ПРЕОБРАЗОВАННАЯ СЛАУ 2 (ДЛЯ СХОДИМОСТИ):");
            PrintBookMatrix(A2, b2);

            Console.WriteLine("\n [2.2] РЕШЕНИЕ ПРЕОБРАЗОВАННОЙ СИСТЕМЫ (С ОПЦИОНАЛЬНЫМИ (2.5) И (2.8)):");
            SolveSimpleIteration(
                A2, b2,
                eps: 0.001f,
                checkConvergenceCondition: true,  // проверяем (2.5)
                useCriterion28: true,             // используем критерий (2.8)
                maxIter: 1000,
                verbose: true
            );

            Console.WriteLine("\n [2.3] ЭКСПЕРИМЕНТАЛЬНЫЙ ПОДБОР МИНИМАЛЬНОЙ ПОГРЕШНОСТИ ε:");
            float[] epsilons = { 1e-1f, 5e-2f, 1e-2f, 5e-3f, 1e-3f, 5e-4f, 1e-4f, 1e-5f };
            foreach (float eps in epsilons)
            {
                bool converged = SolveSimpleIteration(
                    A2, b2,
                    eps: eps,
                    checkConvergenceCondition: true,
                    useCriterion28: true,
                    maxIter: 5000,
                    verbose: false
                );
                Console.WriteLine($"  ε = {eps:E1} -> {(converged ? "сходится" : "НЕ сходится / не укладывается в лимит итераций")}");
            }

            // --- ЗАДАНИЕ 3: МЕТОД ПРОГОНКИ ---
            PrintSectionTitle("ЗАДАНИЕ 3: МЕТОД ПРОГОНКИ (УНИВЕРСАЛЬНЫЙ МОДУЛЬ)");

            float[] sub = { 0, 1, 1 };
            float[] diag = { 4, 4, 4 };
            float[] super = { 1, 1, 0 };
            float[] f = { 5, 6, 5 };

            Console.WriteLine(" >>> ТЕСТИРОВАНИЕ НА ТРЕХДИАГОНАЛЬНОЙ МАТРИЦЕ:");
            SolveTridiagonal(sub, diag, super, f);

            Console.WriteLine("\n" + new string('═', TotalWidth));
            Console.WriteLine(" ВСЕ ПУНКТЫ ЗАДАНИЯ ВЫПОЛНЕНЫ. Нажми любую клавишу...");
            Console.ReadKey();
        }

        #region Алгоритмы

        static void SolveGauss(float[,] A, float[] b, bool usePivoting)
        {
            int n = b.Length;
            float[,] m = (float[,])A.Clone();
            float[] resB = (float[])b.Clone();

            for (int i = 0; i < n; i++)
            {
                if (usePivoting)
                {
                    int max = i;
                    for (int k = i + 1; k < n; k++)
                        if (Math.Abs(m[k, i]) > Math.Abs(m[max, i])) max = k;

                    if (max != i)
                    {
                        for (int k = i; k < n; k++)
                            (m[i, k], m[max, k]) = (m[max, k], m[i, k]);
                        (resB[i], resB[max]) = (resB[max], resB[i]);
                    }
                }

                float pivot = m[i, i];
                if (Math.Abs(pivot) < 1e-6f)
                {
                    Console.WriteLine(" Ошибка: деление на почти нулевой элемент (вырожденная или плохо обусловленная система).");
                    return;
                }

                for (int j = i; j < n; j++) m[i, j] /= pivot;
                resB[i] /= pivot;

                for (int k = i + 1; k < n; k++)
                {
                    float factor = m[k, i];
                    for (int j = i; j < n; j++) m[k, j] -= factor * m[i, j];
                    resB[k] -= factor * resB[i];
                }
            }

            float[] x = new float[n];
            for (int i = n - 1; i >= 0; i--)
            {
                x[i] = resB[i];
                for (int j = i + 1; j < n; j++) x[i] -= m[i, j] * x[j];
            }
            Console.WriteLine($"  Результат X: [{string.Join(" ; ", x)}]");
        }

        /// <summary>
        /// МПИ: опциональная проверка (2.5) и критерий окончания (2.9) или (2.8).
        /// Возвращает true, если завершилось по критерию, false — если достигнут maxIter.
        /// </summary>
        static bool SolveSimpleIteration(
            float[,] A,
            float[] b,
            float eps,
            bool checkConvergenceCondition,
            bool useCriterion28,
            int maxIter = 1000,
            bool verbose = true)
        {
            int n = b.Length;
            float[,] alpha = new float[n, n];
            float[] beta = new float[n];

            for (int i = 0; i < n; i++)
            {
                beta[i] = b[i] / A[i, i];
                for (int j = 0; j < n; j++)
                    alpha[i, j] = (i == j) ? 0 : -A[i, j] / A[i, i];
            }

            float norm = 0;
            for (int i = 0; i < n; i++)
            {
                float rowSum = 0;
                for (int j = 0; j < n; j++) rowSum += Math.Abs(alpha[i, j]);
                norm = Math.Max(norm, rowSum);
            }

            if (verbose)
            {
                Console.WriteLine("\n Канонический вид x = αx + β сформирован.");
                Console.WriteLine($" Норма матрицы ||α|| = {norm:F4}");
            }

            if (checkConvergenceCondition && verbose)
            {
                Console.WriteLine(norm < 1
                    ? " Условие (2.5) выполнено: процесс должен сходиться."
                    : " Условие (2.5) НЕ выполнено: сходимость не гарантирована.");
            }

            float[] x = (float[])beta.Clone();
            float[] xNext = new float[n];
            int iter = 0;
            bool converged = false;

            while (iter < maxIter)
            {
                for (int i = 0; i < n; i++)
                {
                    float sum = beta[i];
                    for (int j = 0; j < n; j++) sum += alpha[i, j] * x[j];
                    xNext[i] = sum;
                }

                float maxDiff = 0;
                for (int i = 0; i < n; i++)
                    maxDiff = Math.Max(maxDiff, Math.Abs(xNext[i] - x[i]));

                float criterion28 = 0;
                if (useCriterion28 && norm < 1)
                    criterion28 = (norm / (1 - norm)) * maxDiff;

                if (verbose && (iter < 3 ||
                                (!useCriterion28 && maxDiff < eps) ||
                                (useCriterion28 && criterion28 < eps)))
                {
                    if (useCriterion28 && norm < 1)
                        Console.WriteLine($"  Итер {iter + 1,2}: ||x_k - x_k-1|| = {maxDiff:E3} | Критерий(2.8) = {criterion28:E3}");
                    else
                        Console.WriteLine($"  Итер {iter + 1,2}: ||x_k - x_k-1|| = {maxDiff:E3}");
                }

                if (!useCriterion28)
                {
                    // Критерий (2.9): ||x^{(k)} - x^{(k-1)}|| <= eps
                    if (maxDiff <= eps)
                    {
                        converged = true;
                        break;
                    }
                }
                else
                {
                    // Критерий (2.8): ||x^{(k)} - x^{(k-1)}|| <= (1 - ||α||)/||α|| * eps
                    if (norm < 1 && criterion28 <= eps)
                    {
                        converged = true;
                        break;
                    }
                }

                Array.Copy(xNext, x, n);
                iter++;
            }

            if (verbose)
            {
                if (converged)
                    Console.WriteLine($"\n Решение МПИ: [{string.Join(" ; ", xNext)}] (итераций: {iter + 1})");
                else
                    Console.WriteLine($"\n МПИ не достиг критерия за {maxIter} итераций (возможна расходимость или слишком малое ε).");
            }

            return converged;
        }

        static void SolveTridiagonal(float[] a, float[] c, float[] b, float[] d)
        {
            int n = d.Length;
            float[] P = new float[n];
            float[] Q = new float[n];

            P[0] = -b[0] / c[0];
            Q[0] = d[0] / c[0];

            for (int i = 1; i < n; i++)
            {
                float den = c[i] + a[i] * P[i - 1];
                if (Math.Abs(den) < 1e-6f)
                {
                    Console.WriteLine(" Ошибка: нулевой знаменатель в методе прогонки (вырожденная система).");
                    return;
                }

                if (i < n - 1) P[i] = -b[i] / den;
                Q[i] = (d[i] - a[i] * Q[i - 1]) / den;
            }

            float[] x = new float[n];
            x[n - 1] = Q[n - 1];
            for (int i = n - 2; i >= 0; i--) x[i] = P[i] * x[i + 1] + Q[i];

            Console.WriteLine(" Коэффициенты P: " + string.Join(" | ", P));
            Console.WriteLine(" Коэффициенты Q: " + string.Join(" | ", Q));
            Console.WriteLine($"\n Ответ прогонки: [{string.Join(" ; ", x)}]");
        }

        #endregion

        #region Оформление
        static void PrintSectionTitle(string title)
        {
            Console.WriteLine("\n╔" + new string('═', TotalWidth - 2) + "╗");
            int margin = (TotalWidth - 2 - title.Length) / 2;
            Console.WriteLine("║" + new string(' ', margin) + title + new string(' ', TotalWidth - 2 - title.Length - margin) + "║");
            Console.WriteLine("╚" + new string('═', TotalWidth - 2) + "╝");
        }

        static void PrintBookMatrix(float[,] A, float[] b)
        {
            int n = b.Length;
            for (int i = 0; i < n; i++)
            {
                Console.Write("  ║ ");
                for (int j = 0; j < n; j++) Console.Write($"{A[i, j],10:F4} ");
                Console.WriteLine($" ║ │ {b[i],10:F4} │");
            }
        }
        #endregion
    }
}
