import pandas as pd
import matplotlib.pyplot as plt

def plot_separate_data_from_csvs(exp_cd_file='Exp-Cd.csv', exp_cl_file='Exp-Cl.csv', 
                                 simu_file='Simu.csv', save_path='data.png'):
    df_exp_cd = pd.read_csv(exp_cd_file)
    df_exp_cd = df_exp_cd.sort_values(by='AoA').reset_index(drop=True)

    df_exp_cl = pd.read_csv(exp_cl_file)
    df_exp_cl = df_exp_cl.sort_values(by='AoA').reset_index(drop=True)

    df_simu = pd.read_csv(simu_file)
    df_simu = df_simu.sort_values(by='AoA').reset_index(drop=True)

    plt.figure(figsize=(10, 6))

    plt.plot(df_simu["AoA"], df_simu["Simu-Cl"], 
             label="Simu-Cl", marker='s', markersize=4, linestyle='-.', color='red')
    plt.plot(df_simu["AoA"], df_simu["Simu-Cd"], 
             label="Simu-Cd", marker='d', markersize=4, linestyle=':', color='orange')
    plt.plot(df_exp_cl["AoA"], df_exp_cl["Exp-Cl"], 
             label="Exp-Cl", marker='o', markersize=4, linestyle='-', color='blue')
    plt.plot(df_exp_cd["AoA"], df_exp_cd["Exp-Cd"], 
             label="Exp-Cd", marker='x', markersize=4, linestyle='--', color='green')

    plt.xlabel("Angle of attack (degree)")
    plt.ylabel("Aerodynamic force coefficients")
    plt.legend()
    plt.grid(True)

    plt.savefig(save_path)

    plt.show()

if __name__ == "__main__":
    plot_separate_data_from_csvs(
        exp_cd_file='Exp-Cd.csv',
        exp_cl_file='Exp-Cl.csv',
        simu_file='Simu.csv',
        save_path='data.png'
    )
