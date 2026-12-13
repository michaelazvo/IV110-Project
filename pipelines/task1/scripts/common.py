"""Shared constants. MAF bins are chosen so that each bin is a clean range of minor-allele COUNTS
(with 500 people: MAC 1 = 0.1 %, MAC 5 = 0.5 %, MAC 10 = 1 %, MAC 25 = 2.5 %, MAC 50 = 5 %)."""
BIN_EDGES = [0, 0.0015, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5000001]
BIN_LABELS = ["singleton", "0.2-0.5%", "0.5-1%", "1-2%", "2-5%",
              "5-10%", "10-20%", "20-30%", "30-40%", "40-50%"]
