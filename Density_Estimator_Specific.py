import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.spatial import Voronoi, voronoi_plot_2d
from shapely.geometry import Polygon
import subprocess
import progressbar
######################################################
Catalogue_Name  = 'SpecObjv27.fits'
RA_Column_Name  = 'RA'
DEC_Column_Name = 'DEC'
z_Column_Name   = 'Z'
ID_Column_Name  = 'CATAID'

Cutout_HalfWidth   = 5.9
Redshift_HalfWidth = 0.003335640952

#Assuming same column names for specific catalogue
Specific_Catalogue_Name = 'Specific_Sources.fits'

plot_figures = 'No'   #WARNING: Time consuming
######################################################

print('\nStarting the density estimation code\n')
Full_Catalogue = fits.open('Input/' + Catalogue_Name)[1].data
Len_Catalogue  = len(Full_Catalogue[RA_Column_Name])
print('Name of the input catalogue         : ', Catalogue_Name)
print('Size of the input catalogue (rows)  : ', Len_Catalogue)
print('Name of RA column                   : ', RA_Column_Name)
print('Name of DEC column                  : ', DEC_Column_Name)
print('Name of redshift column             : ', z_Column_Name)

Specific_Catalogue      = fits.open('Input/' + Specific_Catalogue_Name)[1].data
Len_Specific_Catalogue  = len(Specific_Catalogue[RA_Column_Name])
print('WARNING: Estimating only specific sources from catalogue.')
print('Number of specific sources          : ', Len_Specific_Catalogue)


#Removing old stuff
subprocess.call('rm -f Output_Plots/*', shell=True)
subprocess.call('rm -f Output/*', shell=True)
subprocess.call('rm -f log/*', shell=True)

logfile = open('log/log.txt','a')
logfile.write("Starting the log file for the Density Estimation code.\n")

Areas_Array = np.zeros(Len_Catalogue)


bar = progressbar.ProgressBar(maxval=Len_Catalogue)
bar.start()

for source_i in range(Len_Catalogue):


    #if source_i < 2079:
        #continue    
    #if source_i > 2091:
        #break 
            
    source_RA  = Full_Catalogue[RA_Column_Name][source_i]
    source_DEC = Full_Catalogue[DEC_Column_Name][source_i]
    source_z   = Full_Catalogue[z_Column_Name][source_i]
    source_ID  = Full_Catalogue[ID_Column_Name][source_i]
    
    if source_ID not in Specific_Catalogue[ID_Column_Name]:
        continue
    
    logfile.write('\nEstimating source '+str(source_i)+' with ID,RA,DEC,z: '+str(source_ID)+' '+str(source_RA)+' '+str(source_DEC)+' '+str(source_z))
    
    if source_RA <= -99 or source_DEC <= -99 or source_z <= -99:
        logfile.write(" WARNING: Source coordinates or redshift not defined. Area set to -99")
        source_area = -99
        Areas_Array[source_i] = source_area
        continue
        
    
    Cutout_Catalogue = Full_Catalogue[Full_Catalogue[RA_Column_Name] < (source_RA + Cutout_HalfWidth)]
    Cutout_Catalogue = Cutout_Catalogue[Cutout_Catalogue[RA_Column_Name] > (source_RA - Cutout_HalfWidth)]
    Cutout_Catalogue = Cutout_Catalogue[Cutout_Catalogue[DEC_Column_Name] < (source_DEC + Cutout_HalfWidth)]
    Cutout_Catalogue = Cutout_Catalogue[Cutout_Catalogue[DEC_Column_Name] > (source_DEC - Cutout_HalfWidth)]
    Cutout_Catalogue = Cutout_Catalogue[Cutout_Catalogue[z_Column_Name] < (source_z + Redshift_HalfWidth)]
    Cutout_Catalogue = Cutout_Catalogue[Cutout_Catalogue[z_Column_Name] > (source_z - Redshift_HalfWidth)]
    
    #print(len(Cutout_Catalogue[RA_Column_Name]))

    if len(Cutout_Catalogue[RA_Column_Name]) < 3:
        logfile.write(" WARNING: Not enough sources in cutout. Area set to -99")
        source_area = -99
        Areas_Array[source_i] = source_area
        continue    

    

    
    #print(Cutout_Catalogue[RA_Column_Name] == source_RA)
    #print(np.where(Cutout_Catalogue[RA_Column_Name] == source_RA)[0][0])
    #print(len(Cutout_Catalogue[RA_Column_Name]))
    
    source_index = np.where(Cutout_Catalogue[RA_Column_Name] == source_RA)[0][0]   #Index of the source within the cutout catalogue



    Cutout_Catalogue_Coord = np.column_stack((Cutout_Catalogue[RA_Column_Name], Cutout_Catalogue[DEC_Column_Name]))        
    vor = Voronoi(Cutout_Catalogue_Coord)
    source_vertices = vor.vertices[vor.regions[vor.point_region[source_index]]]    #Vertices around the source
    #print(source_vertices)


    if -1 in vor.regions[vor.point_region[source_index]]:
        logfile.write(' WARNING: Unbounded Voronoi region. Area set to -99')
        source_area  = -99
        plot_warning = 1    
    else:
        pgon = Polygon(source_vertices)
        source_area = pgon.area
        plot_warning = 0
        
    logfile.write('   Area: ' + str(source_area))
    Areas_Array[source_i] = source_area

    if plot_figures == 'Yes':
        fig = voronoi_plot_2d(vor)
        plt.scatter(source_RA, source_DEC, color = 'red', marker = 'x')
        plt.scatter(Cutout_Catalogue[RA_Column_Name][source_index], Cutout_Catalogue[DEC_Column_Name][source_index], color = 'blue')        
        plt.scatter(source_vertices[:,0], source_vertices[:,1], color = 'black', marker = 'x')
        
        if plot_warning == 0:
            xpgon,ypgon = pgon.exterior.xy
            plt.plot(xpgon,ypgon) 
            plt.title('Voronoi plot for source ' + str(source_ID) + '\n Area = ' + str(source_area))
        else: 
            plt.title('Voronoi plot for source ' + str(source_ID) + '\n WARNING: Area = ' + str(source_area))
            
        plt.savefig('Output_Plots/Plot_' + str(source_ID) + '.png')


    bar.update(source_i + 1) 

bar.finish()  
logfile.close()
np.savetxt('Output/Areas.txt', Areas_Array)

c0 = fits.Column(name = 'Id',   array = Full_Catalogue[ID_Column_Name],  format='f8')    #Adding a column
c1 = fits.Column(name = 'RA',   array = Full_Catalogue[RA_Column_Name],  format='f8')    #Adding a column
c2 = fits.Column(name = 'DEC',  array = Full_Catalogue[DEC_Column_Name], format='f8')    #Adding a column
c3 = fits.Column(name = 'z',    array = Full_Catalogue[z_Column_Name],   format='f8')    #Adding a column
c4 = fits.Column(name = 'Area', array = Areas_Array,                     format='f8')    #Adding a column   
Output_Fits = fits.BinTableHDU.from_columns([c0, c1, c2, c3, c4])                            #Creatng a fits file 
Output_Fits.writeto('Output/VoronoiAreas.fits', overwrite = 'True') 




