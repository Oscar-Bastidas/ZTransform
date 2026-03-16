package program;

/**
 * Hello world!
 *
 */

import Jama.EigenvalueDecomposition;
import Jama.Matrix;
import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.io.PrintWriter;
import java.io.File;
import java.io.FileNotFoundException;
import java.io.UnsupportedEncodingException;
import java.util.ArrayList;
import java.util.List;
import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.transform.DftNormalization;
import org.apache.commons.math3.transform.FastFourierTransformer;
import org.apache.commons.math3.transform.TransformType;
import java.sql.*;
import java.io.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.QRDecomposition;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import com.github.psambit9791.jdsp.transform.*;
import com.github.psambit9791.jdsp.signal.peaks.FindPeak;
import com.github.psambit9791.jdsp.signal.peaks.Peak;

// This program calculates the Laplace transform - specifically giving the poles - of backbone dihedral angle oscillations in order to determine
// which residues reach steady state first; user provides: 1) a lower starting file number, 2) an upper ending file number and 3) the sampling rate in seconds
// (NOT Hertz) for what the program should proccess

public class ZTransformAnalysis {
	public static void main(String[] args) throws SQLException {
		// User-defined arguments for the lower and upper files in the sequence the program needs to analyze; these numerical quantities
		// are residue numbers in the protein sequence; third and last argument is sampling rate for finding system frequencies
		String lower = args[0];
		String upper = args[1];
		String samplingPeriod = args[2];

		// First make MariaDB & table where generated data will be stored
                // Database info
		String user = "oscar";
		String password = "myPW";
		String dbURL = "jdbc:mariadb://127.0.0.1:3306/?user=" + user + "&password=" + password + "&allowMultiQueries=true"; // A specific DB isn't invoked b/c it'll be created later
        	// Establish connection to the database
        	Connection conn = null;
		// Make a 'PreparedStatement' object
		PreparedStatement statement = null;

		try {
			// Connect to the database
                        conn = DriverManager.getConnection(dbURL);
                        // Disable 'AutoCommit' in order to send batch or 'transaction' SQL commands
                        conn.setAutoCommit(false);                                                                                                                                     System.out.println("\n\n\nConnected.\n\n\n");

                        // Create database and table
			//String createDB = "CREATE DATABASE IF NOT EXISTS ElIndioAtlacatl;USE ElIndioAtlacatl;CREATE TABLE steadyStateRanking(residue varchar(6),time varchar(6));";
			String createDB = "CREATE DATABASE IF NOT EXISTS MyDB;USE MyDB;CREATE TABLE steadyStateRanking(residue varchar(6),time varchar(6));";
                        // Wrap the SQL string command into something SQL can directly process
                        statement = conn.prepareStatement(createDB);
                        // Now submit the command to MariaDB
                        statement.executeUpdate();
                        // Now actually execute the submitted commands in MariaDB (like hitting the 'Enter' key to execute)
                        conn.commit();
		} // END 'try'
                catch (SQLException ex) {
			System.out.println("Not connected to database from 'main'");
			// If any of the SQL commands should fail for whatever reason, abort all commands and rollback to DB's previous state
			conn.rollback();
                } // END 'catch'

		// Read each individual residue file containing angle vs. time data
		try {
			// Loop to read each file housing the time progressing angle measurements for a given amino acid
			for (int j = Integer.parseInt(lower); j <= Integer.parseInt(upper); j++) {
				// Change & re-compile below if you want to do a different dihedral angle (phi vs. psi)
				//String filename = "ANGLE_PER_RESIDUE_NUM_" + Integer.toString(j) + "_Phi.txt";
				
				// The file below "Chain..._global_RMSD.txt" is just to analyze the global RMSD data
				String filename = "Chain" + Integer.toString(j) + "_global_RMSD.txt"; 
        			
				// Below invokes the static method to read the angle data and sends file number being processed and the sampling rate
				// in order to do the FFT and print out FFT results to files that match snapshot being processed
				String cwd = System.getProperty("user.dir");

				List<Double> angles = readAnglesFromFile(filename, j, samplingPeriod, cwd);
        
        			Complex[] zTransform = calculateZTransform(angles);
        			Complex[] poles = findPoles(zTransform);			

				// Write pole components to its own dedicated file
				PrintWriter writePoleComponents = new PrintWriter(cwd + File.separator + j + "_POLE_Components.txt", "UTF-8");
				for (int k = 0; k < poles.length; k++) {
    					//System.out.printf("Pole %d: %.15f + %.15fi%n", k, poles[k].getReal(), poles[k].getImaginary());
					writePoleComponents.printf("%d: %.15f + %.15fi%n", k, poles[k].getReal(), poles[k].getImaginary());
				} // END 'for'
				writePoleComponents.close();
	
				// Calculate pole magnitude by combining the real & imaginary parts
				PrintWriter writer = new PrintWriter(cwd + File.separator + j + "_POLES.txt", "UTF-8");
				BigDecimal[] combinedPoles = new BigDecimal[poles.length];
				MathContext mc = new MathContext(30, RoundingMode.HALF_UP); // 30 digits of precision

				for (int k = 0; k < poles.length; k++) {
    					// Square the imaginary part
   					BigDecimal imaginarySquared = BigDecimal.valueOf(poles[k].getImaginary()).pow(2, mc);
    
    					// Square the real part
    					BigDecimal realSquared = BigDecimal.valueOf(poles[k].getReal()).pow(2, mc);
    
					// Add both squares
					BigDecimal sumOfSquares = imaginarySquared.add(realSquared, mc);
    
					// Take square root of the sum
					combinedPoles[k] = sumOfSquares.sqrt(mc);
				} // END 'for'

				// Print the pole magnitudes to the output file for pole magnitudes
				for (int i = 0; i < combinedPoles.length; i++) {
    					String formattedValue = combinedPoles[i].setScale(20, RoundingMode.HALF_UP).toString();
    					writer.println(i + 1 + "|" + formattedValue);
				}
				writer.close();

				// Print frequencies for each protein analyzed +++++++++++++++++++++++++++++
				double samplingPeriodAsDouble = Double.parseDouble(samplingPeriod);
				double[] frequencies = calculateFrequencies(poles, samplingPeriodAsDouble);
				PrintWriter printFrequencies = new PrintWriter(cwd + File.separator + j + "_POLE_Frequency_Component_ONLY.txt", "UTF-8");
				for (int q = 0; q < frequencies.length; q++) {
					printFrequencies.println((q + 1) + "|" + frequencies[q]);
				} // END 'for'
				printFrequencies.close();

				// Send to MariaDB amino acid number (file name number) and line location of when assymtope starts for current amino acid
				String residuePolesFile = j + "_POLES.txt";
				try {
					ZTransformAnalysis.rankResidues(j, residuePolesFile, conn);
				} // END 'try'
				catch (SQLException ex) {
					System.out.println("Not connected to database from 'main'");
				} // END 'catch'
			} // END 'for'
		} // END 'try'
		catch (UnsupportedEncodingException ex) {
			System.out.println("Unable to print to file");
		} // END 'catch'
		catch (FileNotFoundException ex) {
                        System.out.println("Unable to print to file");
                } // END 'catch'
	} // END 'main'

// ************************************* STATIC METHODS BELOW *************************************

	private static List<Double> readAnglesFromFile(String filename, int j, String samplingPeriod, String cwd) {
		double samplingPeriodAsDouble = Double.parseDouble(samplingPeriod);
        	List<Double> angles = new ArrayList<>();
        	try (BufferedReader br = new BufferedReader(new FileReader(filename))) {
        	String line;

		while ((line = br.readLine()) != null) {
                	angles.add(Double.parseDouble(line.trim()));	
		} // END 'while'
		
		// Trying to get array proper of angles for doing FFT
		double anglesArray[] = new double[angles.size()];
		// Loop through "angles" List datatype to populate "anglesArray" that "fft" method can work with
		for (int p = 0; p < angles.size(); p++) {
			anglesArray[p] = angles.get(p);
		} // END 'for

		// Call another static method to do FFT on angles in array, not the list data type which is for Z-transform
		fft(anglesArray, j, samplingPeriodAsDouble, cwd);

        	} catch (IOException e) {
            		e.printStackTrace();
        	}
        	return angles;
    	} // END 'readAnglesFromFile'
	

	// Static method to do the FFT on the angles read from the raw data files - this method accessed from "readAnglesFromFile" static method
	private static void fft(double anglesArray[], int j, double samplingPeriodAsDouble, String cwd) {
		double samplingRateInHertzAsDouble = 1/samplingPeriodAsDouble;
		int samplingRateInHertzAsInt = new Double(samplingRateInHertzAsDouble).intValue();

		// Padding "anglesArray" with 56 zeros to get 256 data points to increase peak resolution - the ramaining elements in the new array are
		// automatically initialized to 0 in Java
		double[] anglesArrayPaddedData = new double[256];
		System.arraycopy(anglesArray, 0, anglesArrayPaddedData, 0, anglesArray.length);

		// If for some other application you don't want to pad with zeros, replace "anglesArrayPaddedData" with "anglesArray" which is the original
		// array holding the original quantity of data points
		_Fourier ft = new FastFourier(anglesArrayPaddedData);
		ft.transform();
		boolean onlyPositive = true;
		double[] xOut = ft.getMagnitude(onlyPositive);
		double[] freqBins = ft.getFFTFreq(samplingRateInHertzAsInt, onlyPositive); // Fs is 1E9 Hz - Fs must be in Hz

		// Print frequency spectrum - only positive values
		try {
			PrintWriter writer = new PrintWriter(cwd + File.separator + j + "_PSI_ResNum_FrequencyValues.txt", "UTF-8");
        		for (int b = 0; b < xOut.length; b++) {
                		writer.println(freqBins[b]/1000000 + "|" + xOut[b]); // Dividing by 1E6 gives freq bins in MHz
                	} // END 'for'

        		writer.close();
       		} // END 'try'
		catch (FileNotFoundException ex) {
        		System.out.println("Unable to open the file");
		} // END 'catch'
		catch (IOException ex) {
        		System.out.println("Cannot read the file");
		} // END 'catch'

		// This next part below identifies the peaks in the FFT results; peaks could be located in any indeces for all we know: 2, 5 16 - these index numbers are what's stored here
		FindPeak dftFp = new FindPeak(xOut);
        	Peak middleMan = dftFp.detectPeaks();
		int[] peaks = middleMan.getPeaks();
		
		// Need to explicitly make a new array to contain the 'freqBins' converted to MHz since the original is in Hz
		double[] freqBinsConverted = new double[freqBins.length];
		for (int w = 0; w < freqBinsConverted.length; w++) {
        		freqBinsConverted[w] = freqBins[w]/1000000; // Dividing by 1E6 gives freq bins in MHz ('freqBinsConverted' is now in MHz)
		} // END 'for'
        
		try {
                	PrintWriter writer2 = new PrintWriter(cwd + File.separator + j + "_PSI_ResNum_AllTransformPeaks.txt", "UTF-8");
                	for (int i = 0; i < peaks.length; i++) {
                        	// Peak indeces are converted from an index location number to actual frequencies in the actual frequency units from the sampling rate of the simulations and this is done by multiplying each index by the frequency resolution of the FFT, i.e., the frequency difference between adjacent bins.
				writer2.println(peaks[i] * freqBinsConverted[1]);
                	} // END 'for'
                	writer2.close();
        	} // END 'try'
        	catch (FileNotFoundException ex) {
			System.out.println("Unable to open the file");
		} // END 'catch'
		catch (IOException ex) {
			System.out.println("Cannot read the file");
		} // END 'catch'
	} // END 'fft' static method

	
	// This is the new way of calculating the Z-transform
	private static Complex[] calculateZTransform(List<Double> angles) {
    int n = angles.size();
    Complex[] zTransform = new Complex[n];

    for (int k = 0; k < n; k++) {
        Complex sum = Complex.ZERO;
        for (int i = 0; i < n; i++) {
            // z = e^(-s*T) where s = j*omega and T = 1 (assuming unit sampling period)
            // Here, we use z = e^(-j*2*pi*k/n) to evaluate at n points around the unit circle
            Complex z = new Complex(Math.cos(2 * Math.PI * k / n), -Math.sin(2 * Math.PI * k / n));
            Complex term = z.pow(-i).multiply(angles.get(i));
            sum = sum.add(term);
        }
        zTransform[k] = sum;
    }

    return zTransform;
} // END 'calculateZTransform'

// ************************************************************ A correct pole finder, but works with both low and high order systems (superior capability)
private static Complex[] findPoles(Complex[] zTransform) {
    int n = zTransform.length;

    // Create companion matrix
    RealMatrix companion = createCompanionMatrix(zTransform);

    // Perform QR decomposition
    QRDecomposition qr = new QRDecomposition(companion);

    // Iterate to find eigenvalues (poles)
    RealMatrix H = companion;
    for (int i = 0; i < 100; i++) { // Max 100 iterations
        RealMatrix Q = qr.getQ();
        RealMatrix R = qr.getR();
        H = R.multiply(Q);
        qr = new QRDecomposition(H);
    }

    // Extract poles from the diagonal of H
    Complex[] poles = new Complex[n - 1];
    for (int i = 0; i < n - 1; i++) {
        double real = H.getEntry(i, i);
        double imag = (i < n - 2) ? H.getEntry(i, i + 1) : 0;
        poles[i] = new Complex(real, imag);
    }

    return poles;
}

private static RealMatrix createCompanionMatrix(Complex[] zTransform) {
    int n = zTransform.length - 1;
    double[][] companionArray = new double[n][n];

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i == n - 1) {
                companionArray[i][j] = -zTransform[j].getReal() / zTransform[n].getReal();
            } else if (j == i + 1) {
                companionArray[i][j] = 1;
            } else {
                companionArray[i][j] = 0;
            }
        }
    }

    return new Array2DRowRealMatrix(companionArray);
}
// ************************************************************ END of A correct pole finder, but works with low and high order systems (superior capability)

private static double[] calculateFrequencies(Complex[] poles, double samplingPeriodAsDouble) {
    double[] frequencies = new double[poles.length];
    for (int i = 0; i < poles.length; i++) {
        frequencies[i] = Math.abs(poles[i].getImaginary()) / (2 * Math.PI * samplingPeriodAsDouble);
    }
    return frequencies;
}

// **************************************** FINDING ASYMPTOTE - 7 ************************************
    public static int findAsymptote(String fileName) {
        try (BufferedReader reader = new BufferedReader(new FileReader(fileName))) {
            String line;
            int lineNumber = 0;
            List<Double> numbers = new ArrayList<>();
            
            // Read all numbers into a list
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                try {
                    double number = Double.parseDouble(line.trim());
                    numbers.add(number);
                } catch (NumberFormatException e) {
                    System.out.println("Wassup number format at line " + lineNumber + ": " + line);
                }
            }
            
            // Process the numbers from the end
            int totalNumbers = 0;
            int numbersOutsideRange = 0;
            int asymptoteStart = numbers.size();
            
            for (int i = numbers.size() - 1; i >= 0; i--) {
                double number = numbers.get(i);
                totalNumbers++;
                
                if (number < 0.95 || number >= 1) {
                    numbersOutsideRange++;
                }
                
                // Check if we've exceeded the 10% tolerance
                if ((double) numbersOutsideRange / totalNumbers > 0.1) {
                    asymptoteStart = i + 2; // +1 for 1-based indexing, +1 to exclude the violating number
                    break;
                }
            }
            
            // If we've found a valid asymptote region
            if (asymptoteStart <= numbers.size()) {
                return asymptoteStart;
            } else {
                return -1; // No valid asymptote region found
            }
        } catch (IOException e) {
            System.out.println("Error reading the file: " + e.getMessage());
            return -1; // Error occurred
        }
    }
// **************************************** END FINDING ASYMPTOTE - 7 ****************************************
	
	public static void rankResidues(int j, String residuePolesFile, Connection conn) throws SQLException {
		// Above, 'j' is present residue number being analyzed & 'fileName' is the file being read corresponding to the present residue 'j' and
		// ''asymptoteStartLine' will be sent to MariaDB table for ranking which amino acids reach steady-state first ('asymptoteStartLine'
		// which says when the current amino acid will reach steady state will be returned by 'findAsymptote' static method which is invoked
		// in this method)
		int asymptoteStartsHere = findAsymptote(residuePolesFile);
		
		// Make a 'PreparedStatement' object
		PreparedStatement statement = null;

		try {
			// Disable 'AutoCommit' in order to send batch or 'transaction' SQL commands
			conn.setAutoCommit(false);
			
			// Create database and table
			String updateDB = "USE ElIndioAtlacatl;INSERT INTO steadyStateRanking (residue, time) VALUES ('" + j + "', '" + asymptoteStartsHere + "');";
			// Wrap the SQL string command into something SQLN can directly process
			statement = conn.prepareStatement(updateDB);
			// Now submit the command to MariaDB
			statement.executeUpdate();
			// Now actually execute the submitted commands in MariaDB (like hitting the 'Enter' key to execute)
			conn.commit();
		} // END 'try' block
		catch (SQLException e) {
			System.out.println("\n\n\nNot connected.");
			e.printStackTrace();

			// If any of the SQL commands should fail for whatever reason, abort all
			// commands and rollback to DB's pr3vious state
			conn.rollback();
			e.printStackTrace();
		} // END 'catch' block

	} // END 'rankResidues'

} // END class
