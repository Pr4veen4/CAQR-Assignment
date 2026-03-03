#include <stdio.h>
#include <stdlib.h>
#include "tsqr.h"

extern void dgeqrf_(int*, int*, double*, int*, double*, double*, int*, int*);

void tsqr(double* A, int m, int n, double* Q, double* R)
{
    int m4 = m / 4;
    int info, lwork = -1;
    double wkopt;

    double* tau = malloc(n*sizeof(double));

    dgeqrf_(&m4, &n, A, &m4, tau, &wkopt, &lwork, &info);
    lwork = (int)wkopt;
    double* work = malloc(lwork*sizeof(double));

    double *R0 = malloc(n*n*sizeof(double));
    double *R1 = malloc(n*n*sizeof(double));
    double *R2 = malloc(n*n*sizeof(double));
    double *R3 = malloc(n*n*sizeof(double));

    // ---- Local QR ----
    for(int b=0;b<4;b++)
    {
        double* block = malloc(m4*n*sizeof(double));

        for(int j=0;j<n;j++)
            for(int i=0;i<m4;i++)
                block[i + j*m4] = A[(b*m4 + i) + j*m];

        dgeqrf_(&m4,&n,block,&m4,tau,work,&lwork,&info);

        double* Rblock = (b==0)?R0:(b==1)?R1:(b==2)?R2:R3;

        for(int i=0;i<n;i++)
            for(int j=0;j<n;j++)
                Rblock[i*n+j] = (i<=j)?block[i + j*m4]:0.0;

        free(block);
    }

    int m2 = 2*n;

    double* R01_stack = malloc(m2*n*sizeof(double));
    double* R23_stack = malloc(m2*n*sizeof(double));

    for(int j=0;j<n;j++)
        for(int i=0;i<n;i++)
        {
            R01_stack[i + j*m2]   = R0[i + j*n];
            R01_stack[i+n + j*m2] = R1[i + j*n];

            R23_stack[i + j*m2]   = R2[i + j*n];
            R23_stack[i+n + j*m2] = R3[i + j*n];
        }

    dgeqrf_(&m2,&n,R01_stack,&m2,tau,work,&lwork,&info);
    dgeqrf_(&m2,&n,R23_stack,&m2,tau,work,&lwork,&info);

    double* R01 = malloc(n*n*sizeof(double));
    double* R23 = malloc(n*n*sizeof(double));

    for(int i=0;i<n;i++)
        for(int j=0;j<n;j++)
        {
            R01[i*n+j] = (i<=j)?R01_stack[i + j*m2]:0.0;
            R23[i*n+j] = (i<=j)?R23_stack[i + j*m2]:0.0;
        }

    double* Rfinal_stack = malloc(m2*n*sizeof(double));

    for(int j=0;j<n;j++)
        for(int i=0;i<n;i++)
        {
            Rfinal_stack[i + j*m2]   = R01[i + j*n];
            Rfinal_stack[i+n + j*m2] = R23[i + j*n];
        }

    dgeqrf_(&m2,&n,Rfinal_stack,&m2,tau,work,&lwork,&info);

    for(int i=0;i<n;i++)
        for(int j=0;j<n;j++)
            R[i*n+j] = (i<=j)?Rfinal_stack[i + j*m2]:0.0;

    printf("TSQR R computed via tree reduction.\n");

    free(R0); free(R1); free(R2); free(R3);
    free(R01_stack); free(R23_stack);
    free(R01); free(R23);
    free(Rfinal_stack);
    free(tau);
    free(work);
}
