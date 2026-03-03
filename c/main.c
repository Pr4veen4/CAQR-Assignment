#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "tsqr.h"

int main()
{
    int m = 8000;

    int n_values[] = {10, 20, 40, 80};
    int num_tests = 4;

    for(int t = 0; t < num_tests; t++)
    {
        int n = n_values[t];

        double* A = malloc(m*n*sizeof(double));
        double* R = malloc(n*n*sizeof(double));

        for(int j=0;j<n;j++)
            for(int i=0;i<m;i++)
                A[i + j*m] = (double)rand()/RAND_MAX;

        clock_t start = clock();
        tsqr(A, m, n, NULL, R);
        clock_t end = clock();

        double runtime = (double)(end - start) / CLOCKS_PER_SEC;

        printf("m = %d, n = %d, runtime = %f sec\n", m, n, runtime);

        free(A);
        free(R);
    }

    return 0;
}
