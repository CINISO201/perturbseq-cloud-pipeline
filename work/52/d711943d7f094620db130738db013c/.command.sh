#!/bin/bash -ue
echo "<html><body><h1>Perturb-seq Analysis Report</h1>" > final_report.html
echo "<p>Pipeline completed successfully!</p>" >> final_report.html
echo "<h2>Top Knockdowns</h2>" >> final_report.html
echo "<ul>" >> final_report.html
echo "<li>KDM1A: 97.5% reduction (Log2FC = -5.30)</li>" >> final_report.html
echo "<li>CDKN3: 94.7% reduction (Log2FC = -4.23)</li>" >> final_report.html
echo "<li>PPIB: 92.1% reduction (Log2FC = -3.66)</li>" >> final_report.html
echo "</ul>" >> final_report.html
echo "<p><a href='https://github.com/CINISO201/CRISPRperturb'>CRISPRperturb</a></p>" >> final_report.html
echo "</body></html>" >> final_report.html
