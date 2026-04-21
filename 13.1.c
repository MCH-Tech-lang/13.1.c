#include <stdio.h>
#include <math.h>

typedef struct {
    double s;
    double P;
} number;

int main() {
    number num;
    FILE *F = fopen("file.txt", "w");
    if (F == NULL) {
        printf("ОШИБКА ОТКРЫТИЯ ФАЙЛА");
        return 1;
    }
    
    int size;  
    double sum_P = 0.0, sum_s = 0.0, sum_s2 = 0.0, sum_P2 = 0.0, sum_sP = 0.0;
    double sum_s3 = 0.0, sum_s4 = 0.0, sum_s5 = 0.0, sum_s2P = 0.0;
    double sum_s6 = 0.0, sum_s3P = 0.0;
    double a_c, a_z, r_c, r_z, a, b, r;
    
    printf("Введите количество чисел записываемых в файл: ");
    scanf("%d", &size);
    
    if (size <= 0) {
        printf("Ошибка: количество записываемых чисел не должно быть <= 0");
        fclose(F);
        return 1;
    }
    
    for (int i = 0; i < size; i++) {
        printf("\nВведите число s[%d]: ", i);
        scanf("%lf", &num.s);
        printf("Введите число P[%d]: ", i);
        scanf("%lf", &num.P);
        fprintf(F, "%lf %lf\n", num.P, num.s);
        printf("%lf %lf\n", num.P, num.s);
        
        sum_P += num.P;
        sum_s += num.s;
        sum_s2 += num.s * num.s;
        sum_P2 += num.P * num.P;
        sum_sP += num.s * num.P;
        sum_s3 += num.s * num.s * num.s;
        sum_s4 += num.s * num.s * num.s * num.s;
        sum_s5 += num.s * num.s * num.s * num.s * num.s;
        sum_s6 += pow(num.s, 6);
        sum_s2P += num.s * num.s * num.P;
        sum_s3P += pow(num.s, 3) * num.P;
    }

    // Подсчёт линейной регрессии 
    double sum_2s = sum_s * sum_s;
    double sum_2P = sum_P * sum_P;
    a_c = size * sum_sP - sum_s * sum_P;
    a_z = size * sum_s2 - sum_2s;
    r_c = size * sum_sP - sum_s * sum_P;
    r_z = sqrt((size * sum_s2 - sum_2s) * (size * sum_P2 - sum_2P));
    
    if ((fabs(a_z) < 1e-12) || (fabs(r_z) < 1e-12)) {
        printf("Ошибка: деление на ноль в линейной регрессии\n");
        a = 0;
        b = 0;
        r = 0;
    } else {
        a = a_c / a_z;
        b = (sum_P - a * sum_s) / size;
        r = r_c / r_z;
    }
    
    // Создание матрицы для сбора сумм
    double matrix[3][3];
    double vector_b[3];
    matrix[0][0] = sum_s6;
    matrix[0][1] = sum_s5;
    matrix[0][2] = sum_s3;
    matrix[1][0] = sum_s5;
    matrix[1][1] = sum_s4;
    matrix[1][2] = sum_s2;
    matrix[2][0] = sum_s3;
    matrix[2][1] = sum_s2;
    matrix[2][2] = (double)size;
    
    vector_b[0] = sum_s3P;
    vector_b[1] = sum_s2P;
    vector_b[2] = sum_P;
    
    fprintf(F, "\nМатрица 3x3 и вектор свободных членов:\n");
    fprintf(F, "%lf %lf %lf | %lf\n", matrix[0][0], matrix[0][1], matrix[0][2], vector_b[0]);
    fprintf(F, "%lf %lf %lf | %lf\n", matrix[1][0], matrix[1][1], matrix[1][2], vector_b[1]);
    fprintf(F, "%lf %lf %lf | %lf\n", matrix[2][0], matrix[2][1], matrix[2][2], vector_b[2]);
    
    printf("\nМатрица 3x3 и вектор свободных членов:\n");
    printf("%lf %lf %lf | %lf\n", matrix[0][0], matrix[0][1], matrix[0][2], vector_b[0]);
    printf("%lf %lf %lf | %lf\n", matrix[1][0], matrix[1][1], matrix[1][2], vector_b[1]);
    printf("%lf %lf %lf | %lf\n", matrix[2][0], matrix[2][1], matrix[2][2], vector_b[2]);
    
    // Определитель матрицы
    double i_determinant = ((matrix[1][1] * matrix[2][2]) - (matrix[1][2] * matrix[2][1])) * matrix[0][0];
    double j_determinant = ((matrix[1][0] * matrix[2][2]) - (matrix[1][2] * matrix[2][0])) * matrix[0][1];
    double k_determinant = ((matrix[1][0] * matrix[2][1]) - (matrix[1][1] * matrix[2][0])) * matrix[0][2];
    double determinant = i_determinant - j_determinant + k_determinant;

    double A_coeff, B_coeff, D_coeff; 

    if (fabs(determinant) < 1e-9) {
        printf("Ошибка: Главный определитель близок к нулю. Решение невозможно.\n");
        A_coeff = B_coeff = D_coeff = 0.0;
    } else {
        double DA[3][3], DB[3][3], DD[3][3];

        // Копируем основную матрицу
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                DA[i][j] = matrix[i][j];
                DB[i][j] = matrix[i][j];
                DD[i][j] = matrix[i][j];
            }
        }

        // Замена столбцов на вектор свободных членов
        for (int i = 0; i < 3; i++) {
            DA[i][0] = vector_b[i];
            DB[i][1] = vector_b[i];
            DD[i][2] = vector_b[i];
        }

        // Вычисление определителей по правилу Саррюса
        double Det_A = ((DA[1][1] * DA[2][2]) - (DA[1][2] * DA[2][1])) * DA[0][0] - 
                       ((DA[1][0] * DA[2][2]) - (DA[1][2] * DA[2][0])) * DA[0][1] + 
                       ((DA[1][0] * DA[2][1]) - (DA[1][1] * DA[2][0])) * DA[0][2];

        double Det_B = ((DB[1][1] * DB[2][2]) - (DB[1][2] * DB[2][1])) * DB[0][0] - 
                       ((DB[1][0] * DB[2][2]) - (DB[1][2] * DB[2][0])) * DB[0][1] + 
                       ((DB[1][0] * DB[2][1]) - (DB[1][1] * DB[2][0])) * DB[0][2];
                       
        double Det_D = ((DD[1][1] * DD[2][2]) - (DD[1][2] * DD[2][1])) * DD[0][0] - 
                       ((DD[1][0] * DD[2][2]) - (DD[1][2] * DD[2][0])) * DD[0][1] + 
                       ((DD[1][0] * DD[2][1]) - (DD[1][1] * DD[2][0])) * DD[0][2];

        A_coeff = Det_A / determinant;
        B_coeff = Det_B / determinant;
        D_coeff = Det_D / determinant;
    }
    
    // Закрываем файл, открытый на запись, и читаем данные для расчёта ошибок
    fclose(F);
    FILE *read_file = fopen("file.txt", "r");
    if (read_file == NULL) {
        printf("Ошибка открытия файла для чтения\n");
        return 1;
    }
    
    double SSE_cubic = 0.0;
    double SSE_linear = 0.0;
    double s_val, P_val;
    
    for (int i = 0; i < size; i++) {
        if (fscanf(read_file, "%lf %lf", &P_val, &s_val) != 2) {
            printf("Ошибка чтения данных из файла\n");
            break;
        }
        
        double P_cubic = A_coeff * s_val * s_val * s_val + 
                         B_coeff * s_val * s_val + D_coeff;
        double P_linear = a * s_val + b;
        
        SSE_cubic += (P_val - P_cubic) * (P_val - P_cubic);
        SSE_linear += (P_val - P_linear) * (P_val - P_linear);
    }
    fclose(read_file);
    
    double SST = sum_P2 - (sum_P * sum_P) / size;
    double R_cubic = 0.0;
    if (fabs(SST) > 1e-12) {
        double temp = 1 - SSE_cubic / SST;
        if (temp < 0) temp = 0;
        R_cubic = sqrt(temp);
    }
    
    double MSE_linear = sqrt(SSE_linear / size);
    double MSE_cubic = sqrt(SSE_cubic / size);
    
    // Дозапись результатов в файл
    F = fopen("file.txt", "a");
    if (F == NULL) {
        printf("Ошибка открытия файла для дозаписи\n");
        return 1;
    }
    
    fprintf(F, "\nКоэффициенты кубической регрессии:\n");
    fprintf(F, "A = %lf\n", A_coeff);
    fprintf(F, "B = %lf\n", B_coeff);
    fprintf(F, "D = %lf\n", D_coeff);
    fprintf(F, "Индекс корреляции R = %lf\n", R_cubic);
    fprintf(F, "SSE линейной модели = %lf\n", SSE_linear);
    fprintf(F, "SSE кубической модели = %lf\n", SSE_cubic);
    fprintf(F, "MSE линейной модели = %lf\n", MSE_linear);
    fprintf(F, "MSE кубической модели = %lf\n", MSE_cubic);
    fprintf(F, "Определитель матрицы = %lf\n", determinant);
    fprintf(F, "Сумма чисел s = %lf\n", sum_s);
    fprintf(F, "Сумма чисел P = %lf\n", sum_P);
    fprintf(F, "Сумма чисел s^2 = %lf\n", sum_s2);
    fprintf(F, "Сумма чисел P^2 = %lf\n", sum_P2);
    fprintf(F, "Сумма произведений s*P = %lf\n", sum_sP);
    fprintf(F, "Сумма s^3, s^4, s^5 = %lf %lf %lf\n", sum_s3, sum_s4, sum_s5);
    fprintf(F, "Сумма s^2 * P = %lf\n", sum_s2P);
    fprintf(F, "Линейная регрессия: a = %lf, b = %lf, r = %lf\n", a, b, r);

    printf("\nКоэффициенты кубической регрессии:\n");
    printf("A = %lf\n", A_coeff);
    printf("B = %lf\n", B_coeff);
    printf("D = %lf\n", D_coeff);
    printf("Индекс корреляции R = %lf\n", R_cubic);
    printf("SSE линейной модели = %lf\n", SSE_linear);
    printf("SSE кубической модели = %lf\n", SSE_cubic);
    printf("MSE линейной модели = %lf\n", MSE_linear);
    printf("MSE кубической модели = %lf\n", MSE_cubic);
    printf("Определитель матрицы = %lf\n", determinant);
    printf("Сумма чисел s = %lf\n", sum_s);
    printf("Сумма чисел P = %lf\n", sum_P);
    printf("Сумма чисел s^2 = %lf\n", sum_s2);
    printf("Сумма чисел P^2 = %lf\n", sum_P2);
    printf("Сумма произведений s*P = %lf\n", sum_sP);
    printf("Сумма s^3, s^4, s^5 = %lf %lf %lf\n", sum_s3, sum_s4, sum_s5);
    printf("Сумма s^2 * P = %lf\n", sum_s2P);
    printf("Линейная регрессия: a = %lf, b = %lf, r = %lf\n", a, b, r);
    
    // Построение графика с помощью gnuplot
    FILE *gnuplotPipe = popen("gnuplot -persistent", "w");
    if (gnuplotPipe != NULL) {
        fprintf(gnuplotPipe, "set title 'Регрессионный анализ'\n");
        fprintf(gnuplotPipe, "set xlabel 'S'\n");
        fprintf(gnuplotPipe, "set ylabel 'P'\n");
        fprintf(gnuplotPipe, "set grid\n");
        fprintf(gnuplotPipe, "set xrange [0:6]\n");
        fprintf(gnuplotPipe, "set yrange [12:287]\n");
        fprintf(gnuplotPipe, "f_cubic(x) = %lf*x**3 + %lf*x**2 + %lf\n", A_coeff, B_coeff, D_coeff);
        fprintf(gnuplotPipe, "f_linear(x) = %lf*x + %lf\n", a, b);
        fprintf(gnuplotPipe, "plot 'file.txt' using 2:1 every ::0::%d with points pt 7 title 'Точки', \\\n", size-1);
        fprintf(gnuplotPipe, "     f_linear(x) with lines title 'Линейная', \\\n");
        fprintf(gnuplotPipe, "     f_cubic(x) with lines title 'Кубическая'\n");
        fprintf(gnuplotPipe, "pause mouse close\n");
        fflush(gnuplotPipe);
    } else {
        printf("Ошибка: не удалось открыть gnuplot pipe.\n");
    }
    
    fclose(F);
    return 0;
}
