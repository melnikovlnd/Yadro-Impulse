#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
using namespace std;

const double Fs = 100, Fs_out = 200;
const int N = 10000, M = 32;
const vector<double> freqs = {1, 5, 10, 20, 30, 40, 49};

vector<double> build_lpf(int half_len, double fc) {
    int len = 2 * half_len + 1;
    vector<double> h(len);
    double sum = 0;
    for (int k = -half_len; k <= half_len; k++) {
        double window = 0.42 - 0.5 * cos(M_PI * (k + half_len) / half_len) + 0.08 * cos(2 * M_PI * (k + half_len) / half_len);
        if (k == 0)
            h[k + half_len] = 2.0 * fc * window;
        else
            h[k + half_len] = sin(2 * M_PI * fc * k) / (M_PI * k) * window;
        sum += h[k + half_len];
    }
    for (int i = 0; i < h.size(); i++) {
        h[i] = h[i] / sum * 2.0;
    }
    return h;
}

vector<int> to_int(const vector<double>& h) {
    vector<int> hq(h.size());
    for (int i = 0; i < h.size(); i++)
        hq[i] = round(h[i] * 32767.0);
    return hq;
}

vector<double> generate_sin(double freq, int size, double sample_rate) {
    vector<double> sig(size);
    double phase = 0, dphase = 2 * M_PI * freq / sample_rate;
    for (int i = 0; i < size; i++) {
        sig[i] = sin(phase);
        phase += dphase;
    }
    return sig;
}

vector<int> quant_sig(const vector<double>& sig) {
    int size = sig.size();
    vector<int> sig_q(size);
    double sum_sq_sig = 0, sum_sq_err = 0;
    for (int i = 0; i < size; i++) {
        int q = round(sig[i] * 32767.0);
        sig_q[i] = q;
        double err = sig[i] - q / 32767.0;
        sum_sq_sig += sig[i] * sig[i];
        sum_sq_err += err * err;
    }
    double sp = sum_sq_sig / size, np = sum_sq_err / size;
    cout << "Квантование: СКЗ ошибки = " << sqrt(np) << ", SNR = " << 10 * log10(sp / np) << " дБ\n";
    return sig_q;
}

vector<double> interpolate_double(const vector<double>& sig, const vector<double>& h) {
    int n = 2 * sig.size();
    int half  = (h.size() - 1) / 2;
    vector<double> out(n, 0.0);
    for (int m = 0; m < n; m++) {
        double acc = 0.0;
        for (int k = -half; k <= half; k++) {
            int idx_up = m - k;
            if (idx_up < 0 || idx_up >= n) continue;
            if (idx_up % 2 != 0) continue; 
            int idx_in = idx_up / 2;
            acc += h[k + half] * sig[idx_in];
        }
        out[m] = acc;
    }
    return out;
}

vector<int> interpolate_int(const vector<int>& sig_q, const vector<int>& hq) {
    int n = 2 * sig_q.size();
    int half  = (hq.size() - 1) / 2;
    vector<int> out(n, 0);
    for (int m = 0; m < n; m++) {
        int64_t acc = 0;
        for (int k = -half; k <= half; k++) {
            int idx_up = m - k;
            if (idx_up < 0 || idx_up >= n) continue;
            if (idx_up % 2 != 0) continue;
            int idx_in = idx_up / 2;
            acc += (int64_t)hq[k + half] * sig_q[idx_in];
        }
        int val = ((acc + (1 << 14)) >> 15);
        out[m] = max(-32768, min(32767, val));
    }
    return out;
}

double calc_amp_double(const vector<double>& sig, double freq, double sample_rate) {
    int size = sig.size();
    double re = 0, im = 0;
    double w = 2 * M_PI * freq / sample_rate;
    for (int i = 0; i < size; i++) {
        re += sig[i] * cos(w * i);
        im -= sig[i] * sin(w * i);
    }
    return sqrt(re * re + im * im) / size;
}

double calc_amp_int(const vector<int>& sig, double freq, double sample_rate) {
    int size = sig.size();
    double re = 0, im = 0;
    double w = 2 * M_PI * freq / sample_rate;
    for (int i = 0; i < size; i++) {
        double val = sig[i] / 32767.0;
        re += val * cos(w * i);
        im -= val * sin(w * i);
    }
    return sqrt(re * re + im * im) / size;
}

void analyze_double(const vector<double>& interp, const vector<double>& ideal, double freq) {
    int size = interp.size();
    int skip = 2 * M;
    double sum_sq_sig = 0, sum_sq_err = 0;
    for (int i = skip; i < size; i++) {
        double e = interp[i] - ideal[i];
        sum_sq_err += e * e;
        sum_sq_sig += ideal[i] * ideal[i];
    }
    int cnt = size - skip;
    double np = sum_sq_err / cnt, sp = sum_sq_sig / cnt;
    double mirror = Fs - freq;
    cout << "Double-интерполяция: СКЗ ошибки = " << sqrt(np) << ", SNR = " << 10 * log10(sp / np) << " дБ\n";
    cout << "Спектр (double): |H(" << freq << " Гц)| = " << calc_amp_double(interp, freq, Fs_out) << ", |H(" << mirror << " Гц)| = " << calc_amp_double(interp, mirror, Fs_out) << endl;
}

void analyze_int(const vector<int>& interp, const vector<double>& ideal, double freq) {
    int size = interp.size();
    int skip = 2 * M;
    double sum_sq_sig = 0, sum_sq_err = 0;
    for (int i = skip; i < size; i++) {
        double val = interp[i] / 32767.0;
        double e = val - ideal[i];
        sum_sq_err += e * e;
        sum_sq_sig += ideal[i] * ideal[i];
    }
    int cnt = size - skip;
    double np = sum_sq_err / cnt, sp = sum_sq_sig / cnt;
    double mirror = Fs - freq;
    cout << "Int-интерполяция: СКЗ ошибки = " << sqrt(np) << ", SNR = " << 10 * log10(sp / np) << " дБ\n";
    cout << "Спектр (int): |H(" << freq << " Гц)| = " << calc_amp_int(interp, freq, Fs_out) << ", |H(" << mirror << " Гц)| = " << calc_amp_int(interp, mirror, Fs_out) << endl << endl;
}

int main() {
    cout << fixed << setprecision(6);
    vector<double> h = build_lpf(M, 0.25);
    vector<int> hq = to_int(h);
    for (int i = 0; i < freqs.size(); i++) {
        cout << "--- Частота синуса: " << freqs[i] << " Гц ---\n";
        vector<double> sig = generate_sin(freqs[i], N, Fs);
        vector<int> sig_q = quant_sig(sig);
        vector<double> interp_f = interpolate_double(sig, h);
        vector<double> ideal = generate_sin(freqs[i], 2 * N, Fs_out);
        analyze_double(interp_f, ideal, freqs[i]);
        vector<int> interp_q = interpolate_int(sig_q, hq);
        analyze_int(interp_q, ideal, freqs[i]);
    }
    return 0;
}