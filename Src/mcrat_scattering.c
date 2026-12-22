//
//  mcrat_scattering.c
//  file contains all functions for MCRaT to conduct a compton/Klein-nishina scattering including polarization
//
//  Created by Tyler Parsotan on 7/23/21.
//

#include "mcrat.h"


/* Photon energy (in electron rest frame, normalised to m_e c^2) below which
 * the Thomson limit is used for BOTH the total cross section
 * (kleinNishinaCrossSection) AND the differential/angular sampling
 * (fast path in kleinNishinaScatter). Keeping a single definition guarantees
 * the two approximations switch at the same energy. */
#define THOMSON_LIMIT_ENERGY_RATIO 1e-3


/*
void mullerMatrixRotation(double theta, double *s, FILE *fPtr)
{
    //makes a CCW rotation od the stokes parameters when the photon velocity vector is pointed towards the observer, follows Lundman
    gsl_matrix *M= gsl_matrix_calloc (4, 4); //create matrix thats 4x4 to do rotation as defined in McMaster 1961 (has it to rotate CW in that paper)
    gsl_vector *result= gsl_vector_calloc(4);
    gsl_vector_view stokes;
    
    stokes=gsl_vector_view_array(s, 4);
    //fprintf(fPtr, "sokes parameter before= %e %e %e %e\n", gsl_vector_get(&stokes.vector, 0), gsl_vector_get(&stokes.vector, 1), gsl_vector_get(&stokes.vector, 2), gsl_vector_get(&stokes.vector, 3));
    
    gsl_matrix_set(M, 0,0,1);
    gsl_matrix_set(M, 3,3,1);
    gsl_matrix_set(M, 1,1,cos(2*theta));
    gsl_matrix_set(M, 2,2,cos(2*theta));
    gsl_matrix_set(M, 1,2,-1*sin(2*theta));
    gsl_matrix_set(M, 2,1,sin(2*theta));
    gsl_blas_dgemv(CblasNoTrans, 1, M, &stokes.vector, 0, result); //Ms=s
    
    //fprintf(fPtr, "stokes parameter after= %e %e %e %e\n\n", gsl_vector_get(result, 0), gsl_vector_get(result, 1), gsl_vector_get(result, 2), gsl_vector_get(result, 3));
    
    //save back to the original stokes vector
    *(s+0)=gsl_vector_get(result, 0);
    *(s+1)=gsl_vector_get(result, 1);
    *(s+2)=gsl_vector_get(result, 2);
    *(s+3)=gsl_vector_get(result, 3);
    
    gsl_vector_free(result);
    gsl_matrix_free (M);
    
}
Changed to below function
 */
void mullerMatrixRotation(double phi, double *s, FILE *fPtr)
{
    double c2 = cos(2.0 * phi);
    double s2 = sin(2.0 * phi);
    
    /* Apply the 4x4 Mueller rotation matrix analytically.
     * M * [I, Q, U, V]^T with M as defined above.
     * Save s[1] before overwriting it since s[2] depends on it. */
    double Q_in = s[1];
    double U_in = s[2];
    
    /* s[0] (I) and s[3] (V) are unchanged by rotation */
    s[1] =  c2 * Q_in - s2 * U_in;
    s[2] =  s2 * Q_in + c2 * U_in;
    
    //if ( isnan(*(s+0)) || isnan(*(s+1)) || isnan(*(s+2)) || isnan(*(s+3)) )
    //{
    //    printf("A plane coordinate value is nan\n\n");
    //}
    
}


void findXY(double *v_ph, double *vector, double *x, double *y)
{
    //finds the stokes plane coordinate x,y axis for the photon velocity with respect to some reference vector
    //assumes that pointers point to array of 3 doubles in length
    double norm=0;
    
    *(y+0)= ((*(v_ph+1))*(*(vector+2))-(*(v_ph+2))*(*(vector+1)));
    *(y+1)= -1*((*(v_ph+0))*(*(vector+2))-(*(v_ph+2))*(*(vector+0)));
    *(y+2)= ((*(v_ph+0))*(*(vector+1))-(*(v_ph+1))*(*(vector+0))); // vector X v_ph
    
    if ( (*(y+0)==0) && (*(y+1)==0) && (*(y+2))==0)
    {
        printf("The calculated y stokes plane coordinate value is 0\n\n");
        printf("This is most likely due to the boosted photon velocity vector being parallel to the velocity vector that was used for the lorentz boost. \n\n");
    }

    
    norm=1.0/sqrt( (*(y+0))*(*(y+0)) + (*(y+1))*(*(y+1)) + (*(y+2))*(*(y+2)));
    *(y+0) *= norm;
    *(y+1) *= norm;
    *(y+2) *= norm;
    
    *(x+0)= (*(y+1))*(*(v_ph+2))-(*(y+2))*(*(v_ph+1));
    *(x+1)= -1*((*(y+0))*(*(v_ph+2))-(*(y+2))*(*(v_ph+0)));
    *(x+2)= (*(y+0))*(*(v_ph+1))-(*(y+1))*(*(v_ph+0));
    
    norm=1.0/sqrt( (*(x+0))*(*(x+0)) + (*(x+1))*(*(x+1)) + (*(x+2))*(*(x+2)));
    *(x+0) *= norm;
    *(x+1) *= norm;
    *(x+2) *= norm;
    
}

double findPhi(double *x_old, double *y_old, double *x_new, double *y_new)
{
    //find the angle to rotate the stokes vector to transform from one set of stokes coordinates to another
    //this is given by Lundman
    gsl_vector_view y=gsl_vector_view_array(y_old, 3);
    gsl_vector_view x=gsl_vector_view_array(x_old, 3);
    gsl_vector_view y_prime=gsl_vector_view_array(y_new, 3);
    gsl_vector_view x_prime=gsl_vector_view_array(x_new, 3);
    double factor=0, dot_prod_result=0;
    
    gsl_blas_ddot(&x.vector, &y_prime.vector, &dot_prod_result);
    
    if (dot_prod_result>0)
    {
        factor=1;
    }
    else if (dot_prod_result<0)
    {
        factor=-1;
    }
    else
    {
        factor=0;
    }
    
    gsl_blas_ddot(&y.vector, &y_prime.vector, &dot_prod_result);
    
    if ((dot_prod_result<-1) || (dot_prod_result>1))
    {
        //printf("The old dot poduct was %e, the new one is %e\n",dot_prod_result, round(dot_prod_result));
        dot_prod_result=round(dot_prod_result);//do this rounding so numerical error that causes value to be <-1 or >1 gets rounded and becomes a real value if its close enough to these limits
        //also want to check that we still get something that is between -1 and 1, ie the dot_prod_result isnt -2 for some crazy reason
        if ((dot_prod_result<-1) || (dot_prod_result>1))
        {
            printf("Error calculating the dot product between 2 stokes coordinates. The dot product is %e outside of the valid range of -1 to +1", dot_prod_result);
            exit(1);
        }
            
            
    }
    
    return -1*factor*acos(dot_prod_result);
}

void stokesRotation(double *v, double *v_ph, double *v_ph_boosted, double *s, FILE *fPtr)
{
    //takes 3 velocities of the initial photon, v_ph, the boosted photon, v_ph_boosted. and the boost vector, v
    double z_hat[3]={0,0,1}; //z to calulate stokes
    double x[3]={0,0,0}, y[3]={0,0,0}, x_new[3]={0,0,0}, y_new[3]={0,0,0};//initalize arrays to hold stokes coordinate system
    double phi=0;
    
    //find stokes coordinate sys in orig frame with respect to z axis
    findXY(v_ph, z_hat, x, y);
    
    if ( isnan(*(y+0)) || isnan(*(y+1)) || isnan(*(y+2)))
    {
        printf("A plane coordinate value is nan\n\n");
        printf("This is most likely due to the photon velocity vector being parallel to the z unit vector. \n\n");
        fprintf(fPtr, "A plane coordinate value is nan\n\n");
        fprintf(fPtr, "This is most likely due to the photon velocity vector being parallel to the z unit vector. \n\n");
        fflush(fPtr);
        //can just set x and y to be the proper unit vectors
        x[0]=1;
        x[1]=0;
        x[2]=0;
        
        y[0]=0;
        y[1]=1;
        y[2]=0;
    }

    
    //find stokes coordinate sys in orig frame with respect to boost vector
    findXY(v_ph, v, x_new, y_new);
    if ( isnan(*(y_new+0)) || isnan(*(y_new+1)) || isnan(*(y_new+2)))
    {
        printf("A plane coordinate value is nan\n\n");
        printf("This is most likely due to the photon velocity vector being parallel to the boost unit vector. \n\n");
        fprintf(fPtr, "A plane coordinate value is nan\n\n");
        fprintf(fPtr, "This is most likely due to the boosted photon velocity vector being parallel to the boost unit vector. \n\n");
        fflush(fPtr);
        //can just set x and y to be any perpendicular unit vector, we use a helper unit vector that is in the direction of the smallest element of the v_ph vector
        double helper_vector[3]={0,0,0};
        
        if ((fabs(*(v_ph+2)) < fabs(*(v_ph+0))) && (fabs(*(v_ph+2)) < fabs(*(v_ph+1))))
        {
            //use the z axis
            helper_vector[2]=1;
            
        }
        else if ((fabs(*(v_ph+1)) < fabs(*(v_ph+0))) && (fabs(*(v_ph+1)) < fabs(*(v_ph+2))))
        {
            //use the y axis
            helper_vector[1]=1;
        }
        else
        {
            //use the x axis
            helper_vector[0]=1;
        }
        
        findXY(v_ph, helper_vector, x_new, y_new);
        
        if ( isnan(*(y_new+0)) || isnan(*(y_new+1)) || isnan(*(y_new+2)))
        {
            printf("A plane coordinate value is still nan after using the helper vector\n\n");
            printf("exiting now\n\n");
            fprintf(fPtr, "A plane coordinate value is still nan after using the helper vector\n\n");
            fprintf(fPtr, "exiting now \n\n");
            fflush(fPtr);
            exit(1);
        }
        
    }

    
    phi=findPhi(x, y, x_new, y_new);//now find rotation between the two coordinate systems
    
    //rotate the stokes vector now to put it in the coordinate system fo the boosted photon and the boost evctor
    mullerMatrixRotation(phi, s, fPtr);
    
    
    if ( isnan(*(s+0)) || isnan(*(s+1)) || isnan(*(s+2)) || isnan(*(s+3)) )
    {
        printf("A stokes value is nan\n\n");
    }
     
    
    //find the new coordinates of the rotated stokes vector with the boosted photon and the boost vector
    findXY(v_ph_boosted, v, x, y);
    
    if ( isnan(*(y+0)) || isnan(*(y+1)) || isnan(*(y+2)))
    {
        printf("A plane coordinate value is nan\n\n");
        printf("This is most likely due to the boosted photon velocity vector being parallel to the velocity vector that was used for the lorentz boost. \n\n");
        fprintf(fPtr, "A plane coordinate value is nan\n\n");
        fprintf(fPtr, "This is most likely due to the boosted photon velocity vector being parallel to the velocity vector that was used for the lorentz boost. \n\n");
        fflush(fPtr);
        memcpy(y, y_new, 3*sizeof(double));
        memcpy(x, x_new, 3*sizeof(double));
    }

    
    //find stokes coordinate sys in orig frame with respect to z axis
    findXY(v_ph_boosted, z_hat, x_new, y_new);
    
    if ( isnan(*(y_new+0)) || isnan(*(y_new+1)) || isnan(*(y_new+2)))
    {
        printf("A plane coordinate value is nan\n\n");
        printf("This is most likely due to the boosted photon velocity vector being parallel to the z unit vector. \n\n");
        fprintf(fPtr, "A plane coordinate value is nan\n\n");
        fprintf(fPtr, "This is most likely due to the boosted photon velocity vector being parallel to the z unit vector. \n\n");
        fflush(fPtr);
        //can just set x and y to be the proper unit vectors
        x_new[0]=1;
        x_new[1]=0;
        x_new[2]=0;
        
        y_new[0]=0;
        y_new[1]=1;
        y_new[2]=0;
    }

    
    phi=findPhi(x, y, x_new, y_new);//now find rotation between the two coordinate systems
    
    //do the rotation of the stokes vector to put it in the coordinate system of the boosted photon and the z axis
    mullerMatrixRotation(phi, s, fPtr);
    
    /*
    if ( isnan(*(s+0)) || isnan(*(s+1)) || isnan(*(s+2)) || isnan(*(s+3)) )
    {
        printf("A stokes value is nan\n\n");
    }
     */
    
}

void stokesScatter(double *s,  gsl_vector *ph_p_orig, double *ph_p_scattered, FILE *fPtr)
{
    double dot_prod_result=0, theta=0, phi=0;
    //double *z_axis_electron_rest_frame=malloc(3*sizeof(double)); //basis vector of the z axis in the elctron rest frame //not needed if we are trying to align the memory for these for address contingency with new amd architecture optimization
    double x_tilde[3]={0,0,0}, y_tilde[3]={0,0,0}, x_tilde_new[3]={0,0,0}, y_tilde_new[3]={0,0,0};//initalize arrays to hold stokes coordinate system
    gsl_matrix *scatt= gsl_matrix_calloc (4, 4); //fano's matrix for scattering stokes parameters
    gsl_vector *scatt_result=gsl_vector_calloc (4);
    gsl_vector_view stokes;
    bool do_rotation=false;


    stokes=gsl_vector_view_array(s, 4);

    
    //fill in z-axis basis vector
    double z_axis_electron_rest_frame[4] SIMD_ALIGN; //this should be 3, but we pad it for memory alignment
    *(z_axis_electron_rest_frame+0)=0;
    *(z_axis_electron_rest_frame+1)=0;
    *(z_axis_electron_rest_frame+2)=1;
    
    //find the theta between the incoming and scattered photons, by doing dot product and taking arccos of it
    dot_prod_result=(gsl_vector_get(ph_p_orig,1)*(*(ph_p_scattered+1))+gsl_vector_get(ph_p_orig,2)*(*(ph_p_scattered+2))+gsl_vector_get(ph_p_orig,3)*(*(ph_p_scattered+3)))/(gsl_vector_get(ph_p_orig,0)*(*(ph_p_scattered+0))) ;
    
    if ((dot_prod_result<-1) || (dot_prod_result>1))
    {
        //printf("The old dot poduct was %e, the new one is %e\n",dot_prod_result, round(dot_prod_result));
        dot_prod_result=round(dot_prod_result);//do this rounding so numerical error that causes value to be <-1 or >1 gets rounded and becomes a real value if its close enough to these limits
    }
    theta=acos(dot_prod_result);

    //if we have a photon that is scattered at a theta of 0 or 180 degrees, the stokes plane doesnt have to be rotated. If we try to do that we get nans. compare dot product against machine precision to prevent getting nans
    do_rotation=((gsl_fcmp(dot_prod_result, 1, GSL_DBL_EPSILON) != 0) && (gsl_fcmp(dot_prod_result, -1, GSL_DBL_EPSILON) != 0));
    
    if (do_rotation)
    {
        //orient the stokes coordinate system such that its perpendicular to the scattering plane
        findXY(gsl_vector_ptr(ph_p_orig, 1),z_axis_electron_rest_frame, x_tilde, y_tilde);
        findXY((ph_p_scattered+1),gsl_vector_ptr(ph_p_orig, 1), x_tilde_new, y_tilde_new);
        phi=findPhi(x_tilde, y_tilde, x_tilde_new, y_tilde_new);
        mullerMatrixRotation(phi, s, fPtr);
    }
    

    
    //do the scattering of the stokes parameters
    gsl_matrix_set(scatt, 0,0,1.0+pow(cos(theta), 2.0)+((1-cos(theta))*(gsl_vector_get(ph_p_orig,0) - (*(ph_p_scattered+0)))/(M_EL*C_LIGHT ) ) ); //following lundman's matrix
    gsl_matrix_set(scatt, 0,1, sin(theta)*sin(theta));
    gsl_matrix_set(scatt, 1,0, sin(theta)*sin(theta));
    gsl_matrix_set(scatt, 1,1,1.0+cos(theta)*cos(theta));
    gsl_matrix_set(scatt, 2,2, 2.0*cos(theta));
    gsl_matrix_set(scatt, 3,3, 2.0*cos(theta)+ ((cos(theta))*(1-cos(theta))*(gsl_vector_get(ph_p_orig,0) - (*(ph_p_scattered+0)))/(M_EL*C_LIGHT )) );
    //gsl_matrix_scale(scatt, (gsl_vector_get(result,0)/(*(ph_p_scattered+0)))*((gsl_vector_get(result,0)/(*(ph_p_scattered+0))))*0.5*3*THOM_X_SECT/(8*M_PI) ); //scale the matrix by 0.5*r_0^2 (\epsilon/\epsilon_0)^2 DONT NEED THIS BECAUSE WE NORMALIZE STOKES VECTOR SO THIS CANCELS ITSELF OUT
    gsl_blas_dgemv(CblasNoTrans, 1, scatt, &stokes.vector, 0, scatt_result);
    
//     fprintf(fPtr,"before s: %e, %e, %e,%e\n", gsl_vector_get(&stokes.vector,0), gsl_vector_get(&stokes.vector,1), gsl_vector_get(&stokes.vector,2), gsl_vector_get(&stokes.vector,3));
//     fprintf(fPtr,"Scatt Matrix 0: %e,%e, %e, %e\n", gsl_matrix_get(scatt, 0,0), gsl_matrix_get(scatt, 0,1), gsl_matrix_get(scatt, 0,2), gsl_matrix_get(scatt, 0,3));
//     fprintf(fPtr,"Scatt Matrix 1: %e,%e, %e, %e\n", gsl_matrix_get(scatt, 1,0), gsl_matrix_get(scatt, 1,1), gsl_matrix_get(scatt, 1,2), gsl_matrix_get(scatt, 1,3));
//     fprintf(fPtr,"Scatt Matrix 2: %e,%e, %e, %e\n", gsl_matrix_get(scatt, 2,0), gsl_matrix_get(scatt, 2,1), gsl_matrix_get(scatt, 2,2), gsl_matrix_get(scatt, 2,3));
//     fprintf(fPtr,"Scatt Matrix 3: %e,%e, %e, %e\n", gsl_matrix_get(scatt, 3,0), gsl_matrix_get(scatt, 3,1), gsl_matrix_get(scatt, 3,2), gsl_matrix_get(scatt, 3,3));
//     fprintf(fPtr,"s: %e, %e, %e,%e\n", gsl_vector_get(scatt_result,0), gsl_vector_get(scatt_result,1), gsl_vector_get(scatt_result,2), gsl_vector_get(scatt_result,3));
         
    
    //normalize and rotate back
    *(s+0)=gsl_vector_get(scatt_result,0)/gsl_vector_get(scatt_result,0); //should be 1.0
    *(s+1)=gsl_vector_get(scatt_result,1)/gsl_vector_get(scatt_result,0);
    *(s+2)=gsl_vector_get(scatt_result,2)/gsl_vector_get(scatt_result,0);
    *(s+3)=gsl_vector_get(scatt_result,3)/gsl_vector_get(scatt_result,0);
    //fprintf(fPtr,"s after norm: %e, %e, %e,%e\n", gsl_vector_get(&stokes.vector,0), gsl_vector_get(&stokes.vector,1), gsl_vector_get(&stokes.vector,2), gsl_vector_get(&stokes.vector,3));
    
    //no need to undo the rotation if we never did it due to the scattering being at an angle of 0 or 180 degrees with respect to the
    // incoming photon
    if (do_rotation)
    {
        //need to find current stokes coordinate system defined in the plane of k-k_0
        findXY((ph_p_scattered+1),gsl_vector_ptr(ph_p_orig, 1), x_tilde, y_tilde);
        
        //then find the new coordinate system between scattered photon 4 onetum and the z axis
        findXY( (ph_p_scattered+1),z_axis_electron_rest_frame, x_tilde_new, y_tilde_new);
        
        //find phi to transform between the two coodinate systems
        phi=findPhi(x_tilde, y_tilde, x_tilde_new, y_tilde_new);
        
        //do the rotation
        mullerMatrixRotation(phi, s, fPtr);
    }
    
    //free(z_axis_electron_rest_frame); //not needed if we are trying to align the memory for these for address contingency with new amd architecture optimization
    gsl_matrix_free(scatt);
    gsl_vector_free(scatt_result);
}


int singleScatter(double *el_comov, double *ph_comov, double *s, gsl_rng * rand, FILE *fPtr)
{
    //This routine performs a scattering between a photon and a moving electron.
    int scattering_occured=0;
    double dotprod_1; //to test orthogonality
    /*
    double *z_axis_electron_rest_frame=malloc(3*sizeof(double)); //basis vector of the z axis in the elctron rest frame
    double *el_v=malloc(3*sizeof(double));
    double *negative_el_v=malloc(3*sizeof(double));
    double *ph_p_prime=malloc(4*sizeof(double));//use this to keep track of how the ph 4 momentum changes with each rotation
    double *el_p_prime=malloc(4*sizeof(double));
     */ // Scratch 4-vectors are stack-allocated with SIMD_ALIGN (was heap malloc).
    double z_axis_electron_rest_frame[3] SIMD_ALIGN; //this should be 3, but we pad it for memory alignment
    double el_v[3] SIMD_ALIGN; //this should be 3, but we pad it for memory alignment
    double negative_el_v[3] SIMD_ALIGN; //this should be 3, but we pad it for memory alignment
    double ph_p_prime[4] SIMD_ALIGN;
    double el_p_prime[4] SIMD_ALIGN;
    
    double phi0=0, phi1=0, phi=0, theta=0;
    double x_tilde[3]={0,0,0}, y_tilde[3]={0,0,0}, x_tilde_new[3]={0,0,0}, y_tilde_new[3]={0,0,0};//initalize arrays to hold stokes coordinate system
    gsl_matrix *rot0= gsl_matrix_calloc (3, 3); //create matricies thats 3x3 to do rotations
    gsl_matrix *rot1= gsl_matrix_calloc (3, 3);
    
    gsl_vector *result0=gsl_vector_calloc (3); //vectors to hold results of rotations
    gsl_vector *result1=gsl_vector_calloc (3);
    gsl_vector *result=gsl_vector_calloc (4);
    gsl_vector *whole_ph_p=gsl_vector_calloc (4);
    gsl_vector *ph_p_orig=gsl_vector_calloc (4) ;//vector to hold the original incoming photon velocity vector in the electron rest frame
    gsl_vector_view ph_p ;//create vector to hold comoving photon and electron 4 momentum
    gsl_vector_view el_p ;
    gsl_vector_view test;
    

    /*
     Dont need these vectors anymore, plus didnt have code to free allocations so it was causing memory leaks
    gsl_vector *result0_x=gsl_vector_alloc (3); //vectors to hold results of rotations for stokes coordinates
    gsl_vector *result1_x=gsl_vector_alloc (3);
    gsl_vector *result0_y=gsl_vector_alloc (3); //vectors to hold results of rotations for stokes coordinates
    gsl_vector *result1_y=gsl_vector_alloc (3);
     */
    
    //fill in z-axis basis vector
    *(z_axis_electron_rest_frame+0)=0;
    *(z_axis_electron_rest_frame+1)=0;
    *(z_axis_electron_rest_frame+2)=1;
    
    /* was for testing against Kraw
    *(s+0)=1; //should be 1.0
    *(s+1)=1;
    *(s+2)=0;
    *(s+3)=0;
    
    *(ph_comov+0)=PL_CONST*1e12/C_LIGHT;
    *(ph_comov+1)=0; //set values of photon prime momentum from doing the scattering to use the vector view of it in dot product
    *(ph_comov+2)=0;
    *(ph_comov+3)=PL_CONST*1e12/C_LIGHT;
    
    theta=85*M_PI/180;
    phi=0;
    dotprod_1=pow(1-(pow(100, -2.0)) ,0.5);
    *(el_comov+0)=100*M_EL*C_LIGHT;
    *(el_comov+1)=100*M_EL*C_LIGHT*dotprod_1*sin(theta)*cos(phi); //set values of photon prime momentum from doing the scattering to use the vector view of it in dot product
    *(el_comov+2)=100*M_EL*C_LIGHT*dotprod_1*sin(theta)*sin(phi);
    *(el_comov+3)=100*M_EL*C_LIGHT*dotprod_1*cos(theta);
     */
    
    //fill in electron velocity array and photon 4 momentum
    *(el_v+0)=(*(el_comov+1))/(*(el_comov+0));
    *(el_v+1)=(*(el_comov+2))/(*(el_comov+0));
    *(el_v+2)=(*(el_comov+3))/(*(el_comov+0));
    //printf("el_v: %e, %e, %e\n", *(el_v+0), *(el_v+1), *(el_v+2));
    
    //lorentz boost into frame where the electron is stationary
    lorentzBoost(el_v, el_comov, el_p_prime, 'e', fPtr);
    lorentzBoost(el_v, ph_comov, ph_p_prime, 'p', fPtr);
    //printf("New ph_p in electron rest frame: %e, %e, %e,%e\n", *(ph_p_prime+0), *(ph_p_prime+1), *(ph_p_prime+2), *(ph_p_prime+3));
    
    //rotate 'stokes plane'
    #if STOKES_SWITCH == ON
    {
        stokesRotation(el_v, (ph_comov+1), (ph_p_prime+1), s, fPtr);
    }
    #endif
    
    //printf(fPtr, "y_tilde: %e, %e, %e\n", *(y_tilde+0), *(y_tilde+1), *(y_tilde+2));
    
    ph_p=gsl_vector_view_array((ph_p_prime+1), 3);
    el_p=gsl_vector_view_array(el_p_prime,4);
    
    gsl_vector_set(ph_p_orig, 0, *(ph_p_prime+0));
    gsl_vector_set(ph_p_orig, 1, *(ph_p_prime+1));
    gsl_vector_set(ph_p_orig, 2, *(ph_p_prime+2));
    gsl_vector_set(ph_p_orig, 3, *(ph_p_prime+3));
    
    //gsl_blas_ddot(&y_tilde_rot.vector, &ph_p.vector, &dotprod_1);
    //fprintf(fPtr, "After lorentz boost Angle between the  y_tilde_rot and the photon velocity vector is: %e\n", acos(dotprod_1/ gsl_blas_dnrm2(&ph_p.vector))*180/M_PI);
    
    phi0=atan2(*(ph_p_prime+2), *(ph_p_prime+1) );
    //fprintf(fPtr,"Photon Phi: %e\n", phi0);
    //rotate the axes so that the photon incomes along the x-axis
    gsl_matrix_set(rot0, 2,2,1);
    gsl_matrix_set(rot0, 0,0,cos(-phi0));
    gsl_matrix_set(rot0, 1,1,cos(-phi0));
    gsl_matrix_set(rot0, 0,1,-sin(-phi0));
    gsl_matrix_set(rot0, 1,0,sin(-phi0));
    gsl_blas_dgemv(CblasNoTrans, 1, rot0, &ph_p.vector, 0, result0);
    
    //printf("Before Scatter rot0: stokes x=(%e, %e, %e) y=(%e, %e, %e)", gsl_vector_get(result0_x,0), gsl_vector_get(result0_x,1), gsl_vector_get(result0_x,2), gsl_vector_get(result0_y,0), gsl_vector_get(result0_y,1), gsl_vector_get(result0_y,2));
    
    //fprintf(fPtr, "y_tilde: %e, %e, %e y_tilde_rot_result: %e, %e, %e\n", *(y_tilde+0), *(y_tilde+1), *(y_tilde+2), gsl_vector_get(y_tilde_rot_result,0), gsl_vector_get(y_tilde_rot_result,1), gsl_vector_get(y_tilde_rot_result,2));
    
    /*
     printf("Rotation Matrix 0: %e,%e, %e\n", gsl_matrix_get(rot0, 0,0), gsl_matrix_get(rot0, 0,1), gsl_matrix_get(rot0, 0,2));
     printf("Rotation Matrix 1: %e,%e, %e\n", gsl_matrix_get(rot0, 1,0), gsl_matrix_get(rot0, 1,1), gsl_matrix_get(rot0, 1,2));
     printf("Rotation Matrix 2: %e,%e, %e\n", gsl_matrix_get(rot0, 2,0), gsl_matrix_get(rot0, 2,1), gsl_matrix_get(rot0, 2,2));
     */
    
    //set values of ph_p_prime equal to the result and get new phi from result
    *(ph_p_prime+1)=gsl_vector_get(result0,0);
    *(ph_p_prime+2)=0;//gsl_vector_get(result,1); //just directly setting it to 0 now?
    *(ph_p_prime+3)=gsl_vector_get(result0,2);
    
    phi1=atan2(gsl_vector_get(result0,2), gsl_vector_get(result0,0));
    
    
    //printf("rotation 1: %e, %e, %e\n",  *(ph_p_prime+1),  *(ph_p_prime+2),  *(ph_p_prime+3));
    //fprintf(fPtr, "Photon Phi: %e\n", phi1);
    //printf("make sure the vector view is good: %e, %e, %e,%e\n", *(ph_p_prime+0), gsl_vector_get(&ph_p.vector,0), gsl_vector_get(&ph_p.vector,1), gsl_vector_get(&ph_p.vector,2));
    
    
    //rotate around y to bring it all along x
    gsl_matrix_set(rot1, 1,1,1);
    gsl_matrix_set(rot1, 0,0,cos(-phi1));
    gsl_matrix_set(rot1, 2,2,cos(-phi1));
    gsl_matrix_set(rot1, 0,2,-sin(-phi1));
    gsl_matrix_set(rot1, 2,0,sin(-phi1));
    gsl_blas_dgemv(CblasNoTrans, 1, rot1, &ph_p.vector, 0, result1);
    
    //fprintf(fPtr, "y_tilde: %e, %e, %e y_tilde_rot vector view: %e, %e, %e\n", *(y_tilde+0), *(y_tilde+1), *(y_tilde+2), gsl_vector_get(&y_tilde_rot.vector,0), gsl_vector_get(&y_tilde_rot.vector,1), gsl_vector_get(&y_tilde_rot.vector,2));
    
    /*
     printf("Rotation Matrix 0: %e,%e, %e\n", gsl_matrix_get(rot1, 0,0), gsl_matrix_get(rot1, 0,1), gsl_matrix_get(rot1, 0,2));
     printf("Rotation Matrix 1: %e,%e, %e\n", gsl_matrix_get(rot1, 1,0), gsl_matrix_get(rot1, 1,1), gsl_matrix_get(rot1, 1,2));
     printf("Rotation Matrix 2: %e,%e, %e\n", gsl_matrix_get(rot1, 2,0), gsl_matrix_get(rot1, 2,1), gsl_matrix_get(rot1, 2,2));
     */
    
    //set values of ph_p_prime equal to the result and get new phi from result
    *(ph_p_prime+1)=*(ph_p_prime+0);//why setting it to the energy?
    *(ph_p_prime+2)=gsl_vector_get(result1,1);
    *(ph_p_prime+3)=0; //just directly setting it to 0 now?
    
    //printf("rotation 2: %e, %e, %e, %e\n",  *(ph_p_prime+0), *(ph_p_prime+1),  *(ph_p_prime+2),  *(ph_p_prime+3));
    
    //know that the stokes y axis is in -y_hat direction and stokes x asis is in the z_hat direction due to rotations and making inclimg photn come along x_hat direction, dont need to rotate the stokes plane/vector. this happens as the rotations occur (tested in python code)
    //double checking here
    //printf("Before Scatter: stokes x=(%e, %e, %e) y=(%e, %e, %e) ph_p=(%e, %e, %e, %e)\n", gsl_vector_get(result1_x,0), gsl_vector_get(result1_x,1), gsl_vector_get(result1_x,2), gsl_vector_get(result1_y,0), gsl_vector_get(result1_y,1), gsl_vector_get(result1_y,2), *(ph_p_prime+0), *(ph_p_prime+1), *(ph_p_prime+2), *(ph_p_prime+3));
    
    
    //determine if the scattering will occur between photon and electron
    //scattering_occured=comptonScatter(&theta, &phi, rand, fPtr); //determine the angles phi and theta for the photon to scatter into using thompson differential cross section
    scattering_occured=kleinNishinaScatter(&theta, &phi, *(ph_p_prime+0), *(s+1), *(s+2), rand, fPtr);//determine the angles phi and theta for the photon to scatter into using KN differential cross section, if the photon will end up scattering
    
    //fprintf(fPtr,"Phi: %e, Theta: %e\n", phi, theta);
    //theta=2.4475668271885342;
    //phi=4.014719957630734;
    //*(s+0)=1; //should be 1.0
    //*(s+1)=1;
    //*(s+2)=0;
    //*(s+3)=0;
    
    
    if (scattering_occured==1)
    {
        //perform scattering and compute new 4-momenta of electron and photon
        //scattered photon 4 momentum
        //gsl_vector_set(result, 0, (*(ph_p_prime+0))/(1+ (( (*(ph_p_prime+0))*(1-cos(theta)) )/(M_EL*C_LIGHT )) ) ); // scattered energy of photon, 1-cos(theta) not precise for small scattering angles since we now have relativistic electrons
        double half_sin = sin(0.5 * theta);
        gsl_vector_set(result, 0, (*(ph_p_prime+0)) / (1.0 + (((*(ph_p_prime+0)) * (2.0 * half_sin * half_sin)) / (M_EL * C_LIGHT)))); // scattered energy of photon (cancellation-free)

        gsl_vector_set(result, 1, gsl_vector_get(result,0)*cos(theta) );
        gsl_vector_set(result, 2, gsl_vector_get(result,0)*sin(theta)*sin(phi) );//assume phi is clockwise from z to y
        gsl_vector_set(result, 3, gsl_vector_get(result,0)*sin(theta)*cos(phi) );
        //fprintf(fPtr, "New ph_p0=%e Old= %e\n", gsl_vector_get(result,0), *(ph_p_prime+0));
        //gsl_vector_fprintf(fPtr,result, "%e" );
        
        //recalc x_tilde from rotation about y by angle theta do x_tilde=y_tilde X v_ph
        //test =gsl_vector_view_array(gsl_vector_ptr(result, 1), 3);
        
        //scatt_result is a dummy, dont need to change the stokes parameters here, just need to find the axis such that y is out of the plane of k_o-k see Ito figure 12 in polarized emission from stratisfied jets
        
        //gsl_blas_ddot(&y_tilde_rot.vector, &test.vector, &dotprod_1);
        //fprintf(fPtr, "Angle between the  y_tilde_rot and the photon velocity vector is: %e\n", acos(dotprod_1/ gsl_blas_dnrm2(&test.vector))*180/M_PI);
        //gsl_vector_fprintf(fPtr,&y_tilde_rot.vector, "%e" );
        //gsl_vector_fprintf(fPtr,&x_tilde_rot.vector, "%e" );
        
        //exit(0);
        //calculate electron 4 momentum
        //prescattered photon 4 momentum
        gsl_vector_set(whole_ph_p, 0, (*(ph_p_prime+0)));
        gsl_vector_set(whole_ph_p, 1, (*(ph_p_prime+1)));
        gsl_vector_set(whole_ph_p, 2, (*(ph_p_prime+2)));
        gsl_vector_set(whole_ph_p, 3, (*(ph_p_prime+3)));
        
        gsl_vector_sub(whole_ph_p,result); //resut is saved into ph_p vector, unscattered-scattered 4 mometum of photon
        gsl_vector_add(&el_p.vector ,whole_ph_p);
        /*
         printf("After scattering:\n");
         printf("el_p: %e, %e, %e,%e\n", gsl_vector_get(&el_p.vector,0), gsl_vector_get(&el_p.vector,1), gsl_vector_get(&el_p.vector,2), gsl_vector_get(&el_p.vector,3));
         printf("ph_p: %e, %e, %e,%e\n", gsl_vector_get(result,0), gsl_vector_get(result,1), gsl_vector_get(result,2), gsl_vector_get(result,3));
         */
        
        //rotate back to comoving frame
        *(ph_p_prime+0)=gsl_vector_get(result,0);
        *(ph_p_prime+1)=gsl_vector_get(result,1); //set values of photon prime momentum from doing the scattering to use the vector view of it in dot product
        *(ph_p_prime+2)=gsl_vector_get(result,2);
        *(ph_p_prime+3)=gsl_vector_get(result,3);
        gsl_matrix_set_all(rot1,0);
        gsl_matrix_set(rot1, 1,1,1);
        gsl_matrix_set(rot1, 0,0,cos(-phi1));
        gsl_matrix_set(rot1, 2,2,cos(-phi1));
        gsl_matrix_set(rot1, 0,2,sin(-phi1));
        gsl_matrix_set(rot1, 2,0,-sin(-phi1));
        gsl_blas_dgemv(CblasNoTrans, 1, rot1, &ph_p.vector, 0, result1);
        /*
         printf("Photon Phi: %e\n", phi1);
         printf("Rotation Matrix 0: %e,%e, %e\n", gsl_matrix_get(rot1, 0,0), gsl_matrix_get(rot1, 0,1), gsl_matrix_get(rot1, 0,2));
         printf("Rotation Matrix 1: %e,%e, %e\n", gsl_matrix_get(rot1, 1,0), gsl_matrix_get(rot1, 1,1), gsl_matrix_get(rot1, 1,2));
         printf("Rotation Matrix 2: %e,%e, %e\n", gsl_matrix_get(rot1, 2,0), gsl_matrix_get(rot1, 2,1), gsl_matrix_get(rot1, 2,2));
         */
        
        //set values of ph_p_prime to result1 from undoing 2nd rotation
        *(ph_p_prime+1)=gsl_vector_get(result1,0);
        *(ph_p_prime+2)=gsl_vector_get(result1,1);
        *(ph_p_prime+3)=gsl_vector_get(result1,2);
        //printf("Undo rotation 2: %e, %e, %e, %e\n",  *(ph_p_prime+0), *(ph_p_prime+1),  *(ph_p_prime+2),  *(ph_p_prime+3));
        //ignore the electron, dont care about it, undo the first rotation
        gsl_matrix_set_all(rot0,0);
        gsl_matrix_set(rot0, 2,2,1);
        gsl_matrix_set(rot0, 0,0,cos(-phi0));
        gsl_matrix_set(rot0, 1,1,cos(-phi0));
        gsl_matrix_set(rot0, 0,1,sin(-phi0));
        gsl_matrix_set(rot0, 1,0,-sin(-phi0));
        gsl_blas_dgemv(CblasNoTrans, 1, rot0, &ph_p.vector, 0, result0);
        
        
        /*
         printf("Photon Phi: %e\n", phi0);
         printf("Rotation Matrix 0: %e,%e, %e\n", gsl_matrix_get(rot0, 0,0), gsl_matrix_get(rot0, 0,1), gsl_matrix_get(rot0, 0,2));
         printf("Rotation Matrix 1: %e,%e, %e\n", gsl_matrix_get(rot0, 1,0), gsl_matrix_get(rot0, 1,1), gsl_matrix_get(rot0, 1,2));
         printf("Rotation Matrix 2: %e,%e, %e\n", gsl_matrix_get(rot0, 2,0), gsl_matrix_get(rot0, 2,1), gsl_matrix_get(rot0, 2,2));
         */
        
        //now update the array with the new scattered photon 4 monetum
        *(ph_p_prime+1)=gsl_vector_get(result0,0);
        *(ph_p_prime+2)=gsl_vector_get(result0,1);
        *(ph_p_prime+3)=gsl_vector_get(result0,2);

        
        //do the scattering of the stokes vector
        //rotate it by phi and then scatter it and rotate back and then renormalize it such that i=1
        //if (STOKES_SWITCH != 0)
        #if STOKES_SWITCH == ON
        {
            stokesScatter(s, ph_p_orig, ph_p_prime, fPtr);
            
        }
        #endif
                
        //gsl_blas_ddot(&y_tilde_rot.vector, &ph_p.vector, &dotprod_1);
        //fprintf(fPtr, "Angle between the  y_tilde_rot and the photon velocity vector is: %e\n", acos(dotprod_1/ gsl_blas_dnrm2(&ph_p.vector))*180/M_PI);
        
        //printf("Undo rotation 1: %e, %e, %e, %e\n",  *(ph_p_prime+0), *(ph_p_prime+1),  *(ph_p_prime+2),  *(ph_p_prime+3));
        //deboost photon to lab frame
        *(negative_el_v+0)=(-1*(*(el_v+0)));
        *(negative_el_v+1)=(-1*(*(el_v+1)));
        *(negative_el_v+2)=(-1*(*(el_v+2)));
        
        lorentzBoost(negative_el_v, ph_p_prime, ph_comov, 'p', fPtr);
        //printf("Undo boost 1: %e, %e, %e, %e\n",  *(ph_comov+0), *(ph_comov+1),  *(ph_comov+2),  *(ph_comov+3));
        
        
        //dont need to find stokes vector and do previosu rotations, can just find the stokes coordinates in function because the stokes coordinate vectors rotate with the photon vector and no rotations to a new stokes coordinate system are needed
        //if (STOKES_SWITCH != 0)
        #if STOKES_SWITCH == ON
        {
            stokesRotation(negative_el_v, (ph_p_prime+1), (ph_comov+1), s, fPtr);
        }
        #endif
        
        //exit(0);
    }
    
    gsl_matrix_free(rot0); gsl_matrix_free(rot1);gsl_vector_free(result0);gsl_vector_free(result1);gsl_vector_free(result);
    gsl_vector_free(ph_p_orig);
    gsl_vector_free(whole_ph_p);
    //free(ph_p_prime);free(el_p_prime);free(el_v); free(negative_el_v); free(z_axis_electron_rest_frame); //not needed if we are trying to align the memory for these for address contingency with new amd architecture optimization
    
    return scattering_occured;
}

int comptonScatter(double *theta, double *phi, gsl_rng * rand, FILE *fPtr)
{
    
        double y_dum, f_x_dum, x_dum;
        
        //generate random theta and phi angles for scattering
        *phi=gsl_rng_uniform(rand)*2*M_PI;
        //printf("Phi: %e\n", phi);
    
        y_dum=1; //initalize loop to get a random theta
        f_x_dum=0;
        while (y_dum>f_x_dum)
        {
            y_dum=gsl_rng_uniform(rand)*1.09;
            x_dum=gsl_rng_uniform(rand)*M_PI;
            f_x_dum=sin(x_dum)*(1+cos(x_dum)*cos(x_dum));
        }
        *theta=x_dum;
        
        return 1;
}

int kleinNishinaScatter(double *theta, double *phi, double p0, double q, double u, gsl_rng * rand, FILE *fPtr)
{
    double phi_dum=0, cos_theta_dum=0, f_phi_dum=0, phi_y_dum=0, KN_x_section_over_thomson_x_section=0, rand_num=0;
    double mu=0, norm=0;
    int will_scatter=0;
    double energy_ratio = p0 / (M_EL * C_LIGHT); // h*nu / mc^2 , units of p0 is erg/c
        
    #if TAU_CALCULATION == DIRECT
        // determine the KN cross section over the thomson cross section
        KN_x_section_over_thomson_x_section = kleinNishinaCrossSection(energy_ratio);
        rand_num = gsl_rng_uniform(rand);
    #else
        // If we have already properly used the KN cross section to determine the optical depth to scatter, through the calculation of the hot cross section
        // we know that this photon will scatter and dont need to consider the KN cross section again
        KN_x_section_over_thomson_x_section = 1;
    #endif

    if (rand_num <= KN_x_section_over_thomson_x_section)
    {
        double one_minus_cos = 0.0;

        if (energy_ratio < THOMSON_LIMIT_ENERGY_RATIO)
        {
            // Fast, exact analytical sampling in the Thomson regime (zero rejection loops):
            // Invert CDF: 3/8 * int_{-1}^{cos_theta} (1 + x^2) dx = r1  =>  x^3 + 3x = 8*r1 - 4
            double r1 = gsl_rng_uniform(rand);
            double b  = 4.0 * r1 - 2.0;
            double d  = sqrt(b * b + 1.0);
            cos_theta_dum = cbrt(b + d) + cbrt(b - d);

            if (cos_theta_dum > 1.0) cos_theta_dum = 1.0;
            if (cos_theta_dum < -1.0) cos_theta_dum = -1.0;

            one_minus_cos = 1.0 - cos_theta_dum;
            mu = 1.0 + energy_ratio * one_minus_cos;
            *theta = acos(cos_theta_dum);
        }
        else
        {
            // 1. Sample cos(theta) and mu using Kahn's (1956) algorithm (division-free & cancellation-free)
            double two_eps = 2.0 * energy_ratio;
            double p2 = 8.0 / (9.0 + two_eps); // Probability of Branch 2 (avoids p1 rounding to 1.0 at huge eps0)
            int theta_accepted = 0;

            while (!theta_accepted)
            {
                double r1 = gsl_rng_uniform(rand);
                double r2 = gsl_rng_uniform(rand);
                double r3 = gsl_rng_uniform(rand);

                if (r1 > p2)
                {
                    // Branch 1: uniform in mu on [1, 1 + 2*energy_ratio]
                    one_minus_cos = 2.0 * r2;
                    mu = 1.0 + energy_ratio * one_minus_cos;
                    cos_theta_dum = 1.0 - one_minus_cos;
                    double sin_theta2 = one_minus_cos * (2.0 - one_minus_cos);
                    if (mu * r3 <= mu - sin_theta2)
                    {
                        theta_accepted = 1;
                    }
                }
                else
                {
                    // Branch 2: 1/mu^2 distribution on [1, 1 + 2*energy_ratio]
                    one_minus_cos = 2.0 * (1.0 - r2) / (1.0 + two_eps * r2);
                    mu = 1.0 + energy_ratio * one_minus_cos;
                    cos_theta_dum = 1.0 - one_minus_cos;
                    if (2.0 * mu * r3 <= 1.0 + mu * cos_theta_dum * cos_theta_dum)
                    {
                        theta_accepted = 1;
                    }
                }
            }

            // Half-angle formula preserves full theta precision down to theta ~ 1e-150 rad
            double half_omc = 0.5 * one_minus_cos;
            if (half_omc > 1.0) half_omc = 1.0;
            if (half_omc < 0.0) half_omc = 0.0;
            *theta = 2.0 * asin(sqrt(half_omc));
        }

        // 2. Sample phi from conditional polarized distribution P(phi | theta)
        double sin_theta2 = one_minus_cos * (2.0 - one_minus_cos);
        double mu_inv  = 1.0 / mu;
        double mu_inv2 = mu_inv * mu_inv;
        double mu_inv3 = mu_inv2 * mu_inv;

        // Extra sin(theta) Jacobian cancels between numerator and norm
        double f_unpol = mu_inv + mu_inv3 - mu_inv2 * sin_theta2;
        double mod_amp = mu_inv2 * sin_theta2;

        #if STOKES_SWITCH == ON
            double lin_pol = sqrt(q * q + u * u);
            norm = f_unpol + mod_amp * lin_pol;
        #endif

        phi_y_dum = 1.0; // initialize loop to get a random phi
        f_phi_dum = 0.0;

        while (phi_y_dum > f_phi_dum)
        {
            #if STOKES_SWITCH == OFF
            {
                // not considering polarization therefore can just sample between 0 and 2*pi evenly
                phi_dum = gsl_rng_uniform(rand) * 2.0 * M_PI;
                phi_y_dum = -1.0; // exit while loop
            }
            #else
            {
                if (lin_pol < 1e-12 || sin_theta2 < 1e-15)
                {
                    // unpolarized photon or exact forward/backward scatter: azimuthal distribution is flat
                    phi_dum = gsl_rng_uniform(rand) * 2.0 * M_PI;
                    phi_y_dum = -1.0; // exit while loop
                }
                else
                {
                    phi_y_dum = gsl_rng_uniform(rand);
                    phi_dum = gsl_rng_uniform(rand) * 2.0 * M_PI;
                    double c1 = cos(phi_dum);
                    double s1 = sin(phi_dum);
                    double c2 = c1 * c1 - s1 * s1;
                    double s2 = 2.0 * s1 * c1;
                    f_phi_dum = (f_unpol + mod_amp * (q * c2 - u * s2)) / norm; // signs on q and u based on Lundman / McMaster
                }
            }
            #endif
        }
        *phi = phi_dum;
        
        will_scatter = 1;
    }
    else
    {
        will_scatter = 0;
    }
    
    return will_scatter;
}

double kleinNishinaCrossSection(double energy_ratio)
{
    /*
        Calculate the total cross section normalized by the thompson cross section
        given the photon energy (in the electron rest frame) normalized by the electron rest mass energy.
        This is given in the grmonty code and the low energy limit is more continuous and gives very small error
        with respect to the full cross section value (needed for integration when calculating modified cross section).
        Verified that this form of the KN cross section reproduces Rybicki and lightman KN cross section formula
    */
    double result=0;

    if (energy_ratio >= THOMSON_LIMIT_ENERGY_RATIO)
    {
        result=(3. / 4.) * (2. / (energy_ratio * energy_ratio) +
                 (1. / (2. * energy_ratio) -
                  (1. + energy_ratio) / (energy_ratio * energy_ratio * energy_ratio)) * log(1. +
                                2. * energy_ratio) +
                 (1. + energy_ratio) / ((1. + 2. * energy_ratio) * (1. + 2. * energy_ratio))
        );
    }
    else
    {
        result=(1. - 2. * energy_ratio);
    }

    return result;
}

double scatteredPhotonWeight(double weight, double true_optical_depth, double biased_optical_depth)
{
    #if SCATTERING_BIAS_SWITCH == ON
        return weight*(-gsl_expm1(-true_optical_depth))/(-gsl_expm1(-biased_optical_depth));
    #else
        return weight;
    #endif
}
