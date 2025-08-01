import com.google.gson.*;
import java.io.*;
import java.math.BigInteger;
import java.util.*;

public class PolynomialSolver {

    public static void main(String[] args) throws Exception {
        FileReader reader = new FileReader("input.json");
        JsonObject json = JsonParser.parseReader(reader).getAsJsonObject();

        // Extract keys
        JsonObject keys = json.getAsJsonObject("keys");
        int n = keys.get("n").getAsInt();
        int k = keys.get("k").getAsInt();
        int degree = k - 1;

        // Parse x-y pairs from the JSON
        List<BigInteger> xList = new ArrayList<>();
        List<BigInteger> yList = new ArrayList<>();

        for (Map.Entry<String, JsonElement> entry : json.entrySet()) {
            if (entry.getKey().equals("keys")) continue;
            int x = Integer.parseInt(entry.getKey());
            JsonObject obj = entry.getValue().getAsJsonObject();
            int base = obj.get("base").getAsInt();
            String value = obj.get("value").getAsString();

            BigInteger y = new BigInteger(value, base);
            xList.add(BigInteger.valueOf(x));
            yList.add(y);

            if (xList.size() >= k) break;
        }

        // Solve the system
        double[][] matrixA = new double[k][k];
        double[] matrixB = new double[k];

        for (int i = 0; i < k; i++) {
            BigInteger x = xList.get(i);
            BigInteger y = yList.get(i);
            for (int j = 0; j < k; j++) {
                matrixA[i][j] = Math.pow(x.doubleValue(), degree - j);
            }
            matrixB[i] = y.doubleValue();
        }

        double[] coeffs = gaussianElimination(matrixA, matrixB);

        // Only print the constant term (c), which is the last coefficient
        System.out.printf("Constant term (c) = %.2f\n", coeffs[coeffs.length - 1]);
    }

    // Gaussian Elimination method
    public static double[] gaussianElimination(double[][] A, double[] B) {
        int n = B.length;

        for (int p = 0; p < n; p++) {
            int max = p;
            for (int i = p + 1; i < n; i++) {
                if (Math.abs(A[i][p]) > Math.abs(A[max][p])) {
                    max = i;
                }
            }

            double[] temp = A[p];
            A[p] = A[max];
            A[max] = temp;

            double t = B[p];
            B[p] = B[max];
            B[max] = t;

            for (int i = p + 1; i < n; i++) {
                double alpha = A[i][p] / A[p][p];
                B[i] -= alpha * B[p];
                for (int j = p; j < n; j++) {
                    A[i][j] -= alpha * A[p][j];
                }
            }
        }

        double[] x = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            double sum = B[i];
            for (int j = i + 1; j < n; j++) {
                sum -= A[i][j] * x[j];
            }
            x[i] = sum / A[i][i];
        }

        return x;
    }
}
