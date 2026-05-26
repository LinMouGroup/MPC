import tkinter as tk
from tkinter import ttk, messagebox

class AddSubCalculator:
    def __init__(self, root):
        self.root = root
        self.root.title("加减法计算器")
        self.root.geometry("300x200")
        
        # 允许窗口拉伸（默认已设置为True，这里显式写出）
        self.root.resizable(True, True)
        
        # 关键：设置行和列的权重，让它们随窗口放大而分配空间
        # 行权重：第0-3行都能拉伸，权重越大占比越大
        for i in range(4):
            self.root.rowconfigure(i, weight=1)
        # 列权重：第0列（标签）和第1列（输入框）都能拉伸
        self.root.columnconfigure(0, weight=1)
        self.root.columnconfigure(1, weight=3)  # 输入框列权重更大，拉伸更明显

        # 创建输入框和标签（保持不变）
        ttk.Label(root, text="第一个数字:").grid(row=0, column=0, padx=10, pady=10, sticky="w")
        ttk.Label(root, text="第二个数字:").grid(row=1, column=0, padx=10, pady=10, sticky="w")
        ttk.Label(root, text="结果:").grid(row=3, column=0, padx=10, pady=10, sticky="w")

        # 输入框（增加sticky参数，让输入框随列拉伸）
        self.num1_entry = ttk.Entry(root)
        self.num2_entry = ttk.Entry(root)
        self.result_entry = ttk.Entry(root, state="readonly")

        # 放置输入框：sticky="ew" 表示水平方向拉伸（east-west）
        self.num1_entry.grid(row=0, column=1, padx=10, pady=10, sticky="ew")
        self.num2_entry.grid(row=1, column=1, padx=10, pady=10, sticky="ew")
        self.result_entry.grid(row=3, column=1, padx=10, pady=10, sticky="ew")

        # 按钮框架（让框架随窗口拉伸）
        btn_frame = ttk.Frame(root)
        btn_frame.grid(row=2, column=0, columnspan=2, pady=10, sticky="ew")
        # 设置按钮框架所在列的权重（继承父窗口的列权重）
        btn_frame.columnconfigure(0, weight=1)
        btn_frame.columnconfigure(1, weight=1)

        # 加减按钮（让按钮随框架拉伸）
        ttk.Button(btn_frame, text="加", command=self.calculate_add).grid(row=0, column=0, padx=15, pady=5, sticky="ew")
        ttk.Button(btn_frame, text="减", command=self.calculate_sub).grid(row=0, column=1, padx=15, pady=5, sticky="ew")

    # 计算逻辑保持不变
    def calculate_add(self):
        self.calculate("add")
    def calculate_sub(self):
        self.calculate("sub")
    def calculate(self, op):
        try:
            num1 = float(self.num1_entry.get())
            num2 = float(self.num2_entry.get())
            result = num1 + num2 if op == "add" else num1 - num2
            self.result_entry.config(state="normal")
            self.result_entry.delete(0, tk.END)
            self.result_entry.insert(0, f"{result:.2f}")
            self.result_entry.config(state="readonly")
        except ValueError:
            messagebox.showerror("输入错误", "请输入有效的数字！")

if __name__ == "__main__":
    root = tk.Tk()
    app = AddSubCalculator(root)
    root.mainloop()